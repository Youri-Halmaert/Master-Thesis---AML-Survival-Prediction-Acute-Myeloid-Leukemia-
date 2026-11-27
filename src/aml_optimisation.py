"""Repeated nested validation with matched clinical controls and inner CR1 thresholds."""
from pathlib import Path
import json
import itertools
import importlib.metadata
import joblib
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import brier_score_loss, balanced_accuracy_score
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest
from src import aml_pool as pool
from src import aml_imputed_validation as old
from src.aml_associations import read_references
from src.aml_targets import PANELS

REPRESENTATIONS = ['clinical', 'mito', 'therapeutic', 'pathways', 'pca']
FAMILIES = ['linear', 'forest']
MODEL_NAMES = ['previous_clinical'] + [f'{r}_{f}' for r in REPRESENTATIONS for f in FAMILIES]
PATHWAYS = ['R-HSA-611105', 'R-HSA-109581', 'R-HSA-9615933']
COUNTS = [2, 5, 10, 15, 25]


def grids(task, name):
    if name == 'previous_clinical':
        return [{'alpha': 1e-4}] if task == 'survival' else [{'C': v, 'weight': None} for v in [.01, .1, 1.]]
    rep, family = name.rsplit('_', 1)
    if family == 'linear':
        base = ([{'alpha': a} for a in [100., 10., 1., .1, .01]] if task == 'survival' else
                [{'C': v, 'weight': w} for v in [.001, .01, .1, 1., 10.] for w in [None, 'balanced']])
        return [{**p, 'components': n} for n in COUNTS for p in base] if rep == 'pca' else base
    structures = [(3,None,'sqrt'), (5,None,'sqrt'), (15,None,'sqrt'), (3,3,1.),
                  (5,3,1.), (15,3,1.), (5,None,1.), (15,None,1.)]
    base = []
    for i, (leaf, depth, features) in enumerate(structures):
        for weight in ([None] if task == 'survival' else [None, 'balanced']):
            params = {'leaf': leaf, 'depth': depth, 'features': features}
            if task == 'remission': params['weight'] = weight
            if rep == 'pca': params['components'] = [2,5,10,15,25,5,10,15][i]
            base.append(params)
    return base


def load_pathways(root, proteins):
    _, _, reactome = read_references(Path(root) / 'data/references')
    sets, rows = {}, []
    for identifier in PATHWAYS:
        entry = reactome[identifier]
        sets[identifier] = sorted(entry['genes'] & set(proteins.columns))
        if len(sets[identifier]) < 3: raise ValueError('Insufficient pathway coverage')
        for gene in sorted(entry['genes']):
            rows.append({'pathway': identifier, 'name': entry['name'], 'gene': gene, 'available': gene in proteins.columns})
    return sets, rows


class Representation:
    def fit(self, proteins, clinical, pathways):
        self.pre = pool.PoolPreprocessor().fit(proteins, clinical)
        cp, pp = self.pre.transform(proteins, clinical)
        self.indices = {}
        for name, genes in [('mito', PANELS['mito_panel_5']), ('therapeutic', PANELS['therapeutic_targets_2'])]:
            self.indices[name] = [self.pre.genes.index(g) for g in genes if g in self.pre.genes]
            if not self.indices[name]: raise ValueError('No variable panel proteins')
        self.pathway_indices = [[self.pre.genes.index(g) for g in pathways[k] if g in self.pre.genes] for k in PATHWAYS]
        if any(len(i) < 3 for i in self.pathway_indices): raise ValueError('Insufficient training pathway coverage')
        self.path_scaler = StandardScaler().fit(self.pathway_scores(pp))
        self.pca = PCA(n_components=max(COUNTS), svd_solver='randomized', random_state=pool.SEED).fit(pp)
        self.pca_scaler = StandardScaler().fit(self.pca.transform(pp))
        return self

    def pathway_scores(self, pp):
        return np.column_stack([pp[:, indices].mean(axis=1) for indices in self.pathway_indices])

    def transform(self, proteins, clinical):
        cp, pp = self.pre.transform(proteins, clinical)
        result = {'clinical': cp}
        for name in ['mito', 'therapeutic']:
            result[name] = np.column_stack([cp, pp[:, self.indices[name]]])
        result['pathways'] = np.column_stack([cp, self.path_scaler.transform(self.pathway_scores(pp))])
        pcs = self.pca_scaler.transform(self.pca.transform(pp))
        for n in COUNTS: result[f'pca_{n}'] = np.column_stack([cp, pcs[:, :n]])
        return result


def design(matrices, name, params):
    rep = 'clinical' if name == 'previous_clinical' else name.rsplit('_', 1)[0]
    return matrices[f'pca_{params["components"]}' if rep == 'pca' else rep]


def fit(task, name, params, x, c):
    if name.endswith('_forest'):
        kwargs = dict(n_estimators=100, min_samples_leaf=params['leaf'], max_depth=params['depth'],
                      max_features=params['features'], n_jobs=1, random_state=pool.SEED)
        estimator = (RandomSurvivalForest(**kwargs) if task == 'survival' else
                     RandomForestClassifier(**kwargs, class_weight=params['weight']))
    elif task == 'survival':
        estimator = CoxPHSurvivalAnalysis(alpha=params['alpha'], n_iter=200)
    else:
        estimator = LogisticRegression(C=params['C'], class_weight=params['weight'], solver='lbfgs', max_iter=3000, tol=1e-7)
    return old.checked_fit(estimator, x, old.outcomes(c) if task == 'survival' else old.cr1(c), name, [])


def select_candidate(rows):
    table = pd.DataFrame(rows).groupby('candidate').score.agg(['mean', 'count'])
    table = table[table['count'].eq(3)]
    if table.empty: raise RuntimeError('No valid candidate in all three inner folds')
    best = int(table['mean'].idxmax())
    return best, float(table.loc[best, 'mean'])


def choose_threshold(y, probability):
    if len(y) != len(probability) or not np.isfinite(probability).all(): raise ValueError('Invalid inner probabilities')
    thresholds = np.round(np.linspace(.05, .95, 37), 6)
    scores = np.array([balanced_accuracy_score(y, probability >= t) for t in thresholds])
    eligible = np.flatnonzero(np.isclose(scores, scores.max(), atol=1e-12, rtol=0))
    best = sorted(eligible, key=lambda i: (abs(thresholds[i] - .5), thresholds[i]))[0]
    return float(thresholds[best]), float(scores[best])


def evaluate(task, name, ca, cb, pred, threshold):
    rows = []
    pool.collect_metrics(task, name, ca, cb, pred, rows)
    if task == 'remission':
        for row in rows:
            mask = np.ones(len(cb), dtype=bool) if row['cohort'] == 'all' else cb.cohort.eq(row['cohort']).to_numpy()
            y, prob = old.cr1(cb)[mask], pred.probability_CR1.to_numpy()[mask]
            labels = prob >= threshold
            for key in ['balanced_accuracy', 'sensitivity_CR1', 'specificity_no_CR1']:
                row[key + '_at_05'] = row[key]
            row.update(threshold=threshold, balanced_accuracy=float(balanced_accuracy_score(y, labels)),
                       sensitivity_CR1=float(labels[y == 1].mean()), specificity_no_CR1=float((~labels[y == 0]).mean()))
    return rows


def run(root):
    root = Path(root)
    out = root / 'outputs/08_optimisation'; out.mkdir(parents=True, exist_ok=True)
    proteins, clinical = pool.load_data(root)
    pathways, pathway_rows = load_pathways(root, proteins)
    old.csv(out / 'pathway_membership.csv', pathway_rows)
    sources = ['src/aml_optimisation.py', 'src/aml_pool.py', 'src/aml_imputed_validation.py', 'src/aml_targets.py', 'src/aml_associations.py',
               'data/references/ReactomePathways.gmt.zip', 'PROTOCOLE_08_OPTIMISATION.md',
               'outputs/04_impute_sexe_remission_validation/prepared.joblib',
               'outputs/04_impute_sexe_remission_validation/clinique_validation_evaluation.csv']
    manifest = {'seed': pool.SEED, 'repeats': 3, 'outer': 5, 'inner': 3, 'patients': len(clinical),
                'sha256': {f: old.digest(root / f) for f in sources},
                'grids': {t: {n: grids(t, n) for n in MODEL_NAMES} for t in ['survival', 'remission']},
                'versions': {n: importlib.metadata.version(n) for n in ['numpy', 'pandas', 'scikit-learn', 'scikit-survival']}}
    if (out / 'manifest.json').exists():
        assert json.loads((out / 'manifest.json').read_text()) == manifest, 'Stale checkpoint manifest'
    old.jsave(out / 'manifest.json', manifest)
    results = []
    first_audit = json.loads((root / 'outputs/06_allemagne_pool/audit_partitions.json').read_text())
    for repeat in range(1, 4):
        seed = pool.SEED + (repeat - 1) * 1000
        splitter = StratifiedKFold(5, shuffle=True, random_state=seed)
        for fold, (a, b) in enumerate(splitter.split(proteins, pool.strata(clinical)), 1):
            path = out / f'repeat_{repeat}_fold_{fold}.joblib'
            if path.exists():
                saved = joblib.load(path); assert saved['manifest'] == manifest
                results.append(saved); continue
            pa, ca, pb, cb = proteins.iloc[a], clinical.iloc[a], proteins.iloc[b], clinical.iloc[b]
            if repeat == 1:
                assert list(ca.index) == first_audit[fold-1]['train_ids'] and list(cb.index) == first_audit[fold-1]['test_ids']
            print(f'Repeat {repeat}/3 fold {fold}/5: tuning', flush=True)
            tuning, failures, inner_audit, inner_predictions = [], [], [], {}
            for inner, (ia, ib) in enumerate(StratifiedKFold(3, shuffle=True, random_state=seed+fold).split(pa, pool.strata(ca)), 1):
                pre = Representation().fit(pa.iloc[ia], ca.iloc[ia], pathways)
                xa, xb = pre.transform(pa.iloc[ia], ca.iloc[ia]), pre.transform(pa.iloc[ib], ca.iloc[ib])
                inner_audit.append({'inner': inner, 'train_ids': list(ca.index[ia]), 'test_ids': list(ca.index[ib])})
                for task in ['survival', 'remission']:
                    for name in MODEL_NAMES:
                        for candidate, params in enumerate(grids(task, name)):
                            try:
                                model = fit(task, name, params, design(xa, name, params), ca.iloc[ia])
                                z = design(xb, name, params)
                                if task == 'survival':
                                    score = old.uno(old.outcomes(ca.iloc[ia]), old.outcomes(ca.iloc[ib]), model.predict(z))
                                else:
                                    prob = model.predict_proba(z)[:, 1]
                                    score = -brier_score_loss(old.cr1(ca.iloc[ib]), prob)
                                    key = (name, candidate)
                                    if key not in inner_predictions: inner_predictions[key] = np.full(len(ca), np.nan)
                                    inner_predictions[key][ib] = prob
                                if not np.isfinite(score): raise ValueError('Nonfinite tuning score')
                                tuning.append({'task': task, 'model': name, 'inner': inner, 'candidate': candidate, 'score': float(score)})
                            except (ValueError, RuntimeError, ArithmeticError) as error:
                                failures.append({'task': task, 'model': name, 'inner': inner, 'candidate': candidate, 'error': str(error)})
                print(f'Repeat {repeat}/3 fold {fold}/5: inner {inner}/3 complete', flush=True)
            pre = Representation().fit(pa, ca, pathways)
            xa, xb = pre.transform(pa, ca), pre.transform(pb, cb)
            metrics, predictions, choices, models, threshold_training = [], [], [], {}, []
            for task in ['survival', 'remission']:
                predictions_by_model, metrics_by_model, chosen = {}, {}, []
                for name in MODEL_NAMES:
                    rows = [r for r in tuning if r['task'] == task and r['model'] == name]
                    candidate, score = select_candidate(rows)
                    params = grids(task, name)[candidate]
                    threshold, threshold_score = .5, None
                    if task == 'remission':
                        prob = inner_predictions[(name, candidate)]
                        assert np.isfinite(prob).all()
                        if name != 'previous_clinical': threshold, threshold_score = choose_threshold(old.cr1(ca), prob)
                        threshold_training.extend([{'task': task, 'model': name, 'ID': patient, 'probability': float(q),
                                                    'observed_CR1': int(y)} for patient, q, y in zip(ca.index, prob, old.cr1(ca))])
                    model = fit(task, name, params, design(xa, name, params), ca)
                    z = design(xb, name, params)
                    pred = pd.DataFrame({'ID': cb.index, 'cohort': cb.cohort.to_numpy()})
                    if task == 'survival':
                        pred['risk'] = model.predict(z)
                        pred[['survival_12', 'survival_24']] = np.array([f([12.,24.]) for f in model.predict_survival_function(z)])
                    else:
                        pred['probability_CR1'] = model.predict_proba(z)[:, 1]
                        pred['threshold'] = threshold
                        pred['predicted_CR1'] = (pred.probability_CR1 >= threshold).astype(int)
                    met = evaluate(task, name, ca, cb, pred, threshold)
                    predictions_by_model[name] = pred.assign(task=task, model=name)
                    metrics_by_model[name] = met
                    predictions.append(predictions_by_model[name]); metrics.extend(met)
                    row = {'task': task, 'model': name, 'candidate': candidate, 'inner_score': score,
                           'threshold': threshold if task == 'remission' else None, 'threshold_inner_balanced_accuracy': threshold_score, **params}
                    choices.append(row); chosen.append(row)
                    models[(task, name)] = model
                best = max([v for v in chosen if v['model'] != 'previous_clinical'], key=lambda v: v['inner_score'])
                predictions.append(predictions_by_model[best['model']].assign(model='inner_selected', selected_model=best['model']))
                metrics.extend([{**r, 'model': 'inner_selected', 'selected_model': best['model']} for r in metrics_by_model[best['model']]])
                choices.append({**best, 'model': 'inner_selected', 'selected_model': best['model']})
            result = {'manifest': manifest, 'repeat': repeat, 'fold': fold, 'train_ids': list(ca.index),
                      'test_ids': list(cb.index), 'inner': inner_audit, 'pre': pre, 'models': models,
                      'metrics': metrics, 'predictions': pd.concat(predictions, ignore_index=True), 'choices': choices,
                      'tuning': tuning, 'failures': failures, 'threshold_training': threshold_training}
            joblib.dump(result, path, compress=3); results.append(result)
            print(f'Repeat {repeat}/3 fold {fold}/5 SAVED', flush=True)
    for key in ['metrics', 'choices', 'tuning', 'failures', 'threshold_training']:
        old.csv(out / f'{key}.csv', [{'repeat': r['repeat'], 'fold': r['fold'], **row} for r in results for row in r[key]])
    old.csv(out / 'predictions.csv', pd.concat([r['predictions'].assign(repeat=r['repeat'], fold=r['fold']) for r in results]))
    old.jsave(out / 'audit_partitions.json', [{k: r[k] for k in ['repeat', 'fold', 'train_ids', 'test_ids', 'inner']} for r in results])
    verify(root)


def verify(root):
    root = Path(root); out = root / 'outputs/08_optimisation'
    p, c = pool.load_data(root)
    pred = pd.read_csv(out / 'predictions.csv')
    audit = json.loads((out / 'audit_partitions.json').read_text())
    names = MODEL_NAMES + ['inner_selected']
    assert len(audit) == 15 and len(pred) == 252 * 3 * 2 * len(names)
    assert set(pred.model) == set(names) and not pred.duplicated(['repeat', 'task', 'model', 'ID']).any()
    for repeat in range(1,4):
        seen = []
        for split in [r for r in audit if r['repeat'] == repeat]:
            a, b = set(split['train_ids']), set(split['test_ids'])
            assert not a & b and a | b == set(c.index); seen.extend(b)
            inner_seen = []
            for inner in split['inner']:
                x,y = set(inner['train_ids']), set(inner['test_ids'])
                assert not x & y and x | y == a; inner_seen.extend(y)
            assert len(inner_seen) == len(a) and set(inner_seen) == a
            sub = pred[pred.repeat.eq(repeat) & pred.fold.eq(split['fold'])]
            for _, frame in sub.groupby(['task','model']): assert set(frame.ID) == b
        assert len(seen) == 252 and set(seen) == set(c.index)
    r = pred[pred.task.eq('remission')]
    assert r.probability_CR1.between(0,1).all() and r.threshold.between(.05,.95).all()
    np.testing.assert_array_equal(r.predicted_CR1.to_numpy(), r.probability_CR1.ge(r.threshold).astype(int).to_numpy())
    s = pred[pred.task.eq('survival')]
    assert np.isfinite(s[['risk','survival_12','survival_24']]).all().all()
    assert s[['survival_12','survival_24']].ge(0).all().all() and s[['survival_12','survival_24']].le(1).all().all()
    assert s.survival_24.le(s.survival_12 + 1e-10).all()
    choices = pd.read_csv(out / 'choices.csv')
    training = pd.read_csv(out / 'threshold_training.csv')
    for split in audit:
        rows = training[training.repeat.eq(split['repeat']) & training.fold.eq(split['fold'])]
        for name, frame in rows.groupby('model'):
            assert set(frame.ID) == set(split['train_ids']) and not frame.ID.duplicated().any()
            value = .5 if name == 'previous_clinical' else choose_threshold(frame.observed_CR1.to_numpy(), frame.probability.to_numpy())[0]
            chosen = choices[choices.repeat.eq(split['repeat']) & choices.fold.eq(split['fold']) & choices.task.eq('remission') & choices.model.eq(name)]
            assert len(chosen) == 1 and abs(chosen.threshold.iloc[0] - value) < 1e-10
    old.jsave(out / 'verification.json', {'passed': True, 'patients': 252, 'repeats': 3, 'outer_folds': 15,
                                        'inner_folds': 45, 'prediction_rows': len(pred), 'thresholds_recomputed_from_inner_predictions': True})
