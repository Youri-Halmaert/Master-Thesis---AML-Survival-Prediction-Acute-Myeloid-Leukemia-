"""Exploratory pooled German nested validation; never modifies step 04."""
from pathlib import Path
import json
import warnings
import importlib.metadata
import joblib
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import brier_score_loss
from sklearn.preprocessing import StandardScaler
from sksurv.ensemble import RandomSurvivalForest
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from lifelines import KaplanMeierFitter
from threadpoolctl import threadpool_limits
from src import aml_imputed_validation as old

SEED = 20261104
CLINICAL = ['age', 'sex_male', 'ELN_Intermediate', 'ELN_Adverse', 'cohort_validation']
MODELS = ['clinical'] + [f'{family}_{kind}' for family in ['linear', 'pca', 'forest']
                        for kind in ['proteomic', 'combined']]


class PoolPreprocessor(old.Preprocessor):
    def clinical_array(self, c):
        return np.column_stack([super().clinical_array(c), c.cohort.eq('validation')])

    def fit(self, p, c):
        if not p.index.equals(c.index):
            raise ValueError('Patient order mismatch')
        self.training_ids = list(c.index)
        self.eln_mode = c.ELN2017.mode().iloc[0]
        eligible = np.ones(p.shape[1], dtype=bool)
        for cohort in ['discovery', 'validation']:
            rows = c.cohort.eq(cohort)
            if rows.sum() < 2:
                raise ValueError('Each training cohort needs at least two patients')
            eligible &= p.loc[rows].std(ddof=0).gt(1e-12).to_numpy()
        self.genes = list(p.columns[eligible])
        if not self.genes:
            raise ValueError('No eligible proteins')
        self.scalers = {g: StandardScaler().fit(p.loc[c.cohort.eq(g), self.genes])
                        for g in ['discovery', 'validation']}
        self.cs = StandardScaler().fit(self.clinical_array(c))
        return self

    def transform(self, p, c):
        if not p.index.equals(c.index) or not c.cohort.isin(self.scalers).all():
            raise ValueError('Patient order or cohort mismatch')
        z = np.empty((len(c), len(self.genes)))
        for g, scaler in self.scalers.items():
            rows = c.cohort.eq(g).to_numpy()
            if rows.any():
                z[rows] = scaler.transform(p.loc[rows, self.genes])
        return self.cs.transform(self.clinical_array(c)), z


def load_data(root):
    source = Path(root) / 'outputs/04_impute_sexe_remission_validation'
    prepared = joblib.load(source / 'prepared.joblib')
    clinical_path = source / 'clinique_validation_evaluation.csv'
    external = pd.read_csv(clinical_path, index_col='ID').loc[prepared['target_proteins'].index]
    c = pd.concat([prepared['clinical'].assign(cohort='discovery'), external.assign(cohort='validation')])
    p = pd.concat([prepared['proteins'], prepared['target_proteins']]).loc[c.index]
    assert p.index.is_unique and p.index.equals(c.index) and p.shape == (252, 3823)
    assert np.isfinite(p.to_numpy()).all()
    assert c.CR1.isin(['CR1', 'no CR1']).all() and c['Death Event'].isin([0, 1]).all()
    assert c['OS [months]'].gt(0).all()
    return p, c


def strata(c):
    return c.cohort + '_' + c['Death Event'].astype(int).astype(str) + '_' + c.CR1


def grid(task, name):
    if name == 'clinical':
        return [{}] if task == 'survival' else [{'C': v} for v in [.01, .1, 1.]]
    if name.startswith('forest'):
        return [{'leaf': v} for v in [15, 5]]
    if name.startswith('pca'):
        key, values = ('alpha', [10., 1.]) if task == 'survival' else ('C', [.1, 1.])
        return [{'components': n, key: v} for n in [5, 15] for v in values]
    return ([{'fraction': v} for v in [1., .5, .2, .1, .05]] if task == 'survival'
            else [{'C': v} for v in [.01, .1, 1.]])


def design(cp, pp, name, pca=None):
    if name == 'clinical':
        return cp
    z = pca.transform(pp) if pca is not None else pp
    return np.column_stack([cp, z]) if name.endswith('combined') else z


def fit_estimator(task, name, params, x, c, baseline=False):
    if name.startswith('forest'):
        cls = RandomSurvivalForest if task == 'survival' else RandomForestClassifier
        model = cls(n_estimators=200, min_samples_leaf=params['leaf'], max_features='sqrt',
                    n_jobs=2, random_state=SEED)
    elif task == 'remission':
        model = LogisticRegression(C=params['C'], solver='lbfgs', max_iter=3000, tol=1e-7)
    elif name == 'clinical' or name.startswith('pca'):
        model = CoxPHSurvivalAnalysis(alpha=params.get('alpha', 1e-4))
    else:
        penalty = np.ones(x.shape[1])
        if name.endswith('combined'):
            penalty[:len(CLINICAL)] = 0
        kwargs = dict(l1_ratio=.5, penalty_factor=penalty, max_iter=200000, tol=1e-6)
        probe = old.checked_fit(CoxnetSurvivalAnalysis(n_alphas=2, alpha_min_ratio=.95, **kwargs),
                                x, old.outcomes(c), name + '/probe', [])
        fractions = [v for v in [1., .5, .2, .1, .05] if v >= params['fraction']]
        model = CoxnetSurvivalAnalysis(alphas=probe.alphas_[0] * np.array(fractions),
                                      fit_baseline_model=baseline, **kwargs)
    y = old.outcomes(c) if task == 'survival' else old.cr1(c)
    return old.checked_fit(model, x, y, name, [])


def linear_shap(model, x_train, x_test, cp_train, pp_train, cp_test, pp_test, name, pca):
    """Exact interventional SHAP in original standardized predictor space."""
    beta = np.asarray(model.coef_)
    if isinstance(model, CoxnetSurvivalAnalysis):
        beta = beta[:, -1]
    beta = beta.ravel()
    if pca is not None:
        nc = len(CLINICAL) if name.endswith('combined') else 0
        beta = np.r_[beta[:nc], pca.components_.T @ beta[nc:]]
        a = np.column_stack([cp_train, pp_train]) if nc else pp_train
        b = np.column_stack([cp_test, pp_test]) if nc else pp_test
    else:
        a, b = x_train, x_test
    predict = model.decision_function if isinstance(model, LogisticRegression) else model.predict
    base = float(np.mean(predict(x_train)))
    values = (b - a.mean(axis=0)) * beta
    np.testing.assert_allclose(base + values.sum(axis=1), predict(x_test), atol=1e-7, rtol=1e-7)
    return values, base, b


def grouped_forest_shap(model, train, test, names, nc, task, seed, paths=32):
    """Monte Carlo Shapley for a partition of features, not individual SHAP."""
    counts = np.zeros(train.shape[1])
    for tree in model.estimators_:
        used = tree.tree_.feature
        counts += np.bincount(used[used >= 0], minlength=len(counts))
    top = np.argsort(-counts[nc:], kind='stable')[:15] + nc
    individual = list(range(nc)) + list(top)
    rest = np.array([i for i in range(len(names)) if i not in individual])
    groups = [np.array([i]) for i in individual] + [rest]
    labels = [names[i] for i in individual] + ['OTHER_PROTEINS_GROUP']
    predict = model.predict if task == 'survival' else lambda z: model.predict_proba(z)[:, 1]
    rng = np.random.default_rng(seed)
    samples = np.empty((paths, len(test), len(groups)))
    bases = []
    for rep in range(paths):
        donor = train[rng.integers(len(train))]
        current = np.tile(donor, (len(test), 1))
        order = rng.permutation(len(groups))
        batch = [current.copy()]
        for g in order:
            current[:, groups[g]] = test[:, groups[g]]
            batch.append(current.copy())
        predicted = predict(np.vstack(batch)).reshape(len(groups) + 1, len(test))
        samples[rep][:, order] = np.diff(predicted, axis=0).T
        bases.append(predicted[0, 0])
    values = samples.mean(axis=0)
    base = float(np.mean(bases))
    np.testing.assert_allclose(base + values.sum(axis=1), predict(test), atol=1e-7, rtol=1e-7)
    return values, samples.std(axis=0, ddof=1) / np.sqrt(paths), base, labels, individual


def run(root):
    root = Path(root)
    out = root / 'outputs/06_allemagne_pool'
    out.mkdir(exist_ok=True, parents=True)
    p, c = load_data(root)
    source = root / 'outputs/04_impute_sexe_remission_validation'
    manifest = {'seed': SEED, 'patients': len(c), 'proteins': p.shape[1], 'external_validation': False,
                'code': old.digest(Path(__file__)), 'protocol': old.digest(root / 'PROTOCOLE_06_ALLEMAGNE_POOL.md'),
                'inputs': {f: old.digest(source / f) for f in ['prepared.joblib', 'clinique_validation_evaluation.csv']},
                'versions': {n: importlib.metadata.version(n) for n in ['numpy', 'pandas', 'scikit-learn', 'scikit-survival']}}
    if (out / 'manifest.json').exists():
        if json.loads((out / 'manifest.json').read_text()) != manifest:
            raise RuntimeError('Existing run differs; use a separate output directory')
    old.jsave(out / 'manifest.json', manifest)
    outer = StratifiedKFold(5, shuffle=True, random_state=SEED)
    results = []
    for fold, (a, b) in enumerate(outer.split(p, strata(c)), 1):
        checkpoint = out / f'fold_{fold}.joblib'
        if checkpoint.exists():
            result = joblib.load(checkpoint)
            assert result['manifest'] == manifest
            results.append(result)
            continue
        pa, ca, pb, cb = p.iloc[a], c.iloc[a], p.iloc[b], c.iloc[b]
        rows, failures, inner_audit = [], [], []
        print(f'Fold {fold}/5: tuning', flush=True)
        for inner, (ia, ib) in enumerate(StratifiedKFold(3, shuffle=True, random_state=SEED + fold).split(pa, strata(ca)), 1):
            pc, cc, pv, cv = pa.iloc[ia], ca.iloc[ia], pa.iloc[ib], ca.iloc[ib]
            pre = PoolPreprocessor().fit(pc, cc)
            ct, pt = pre.transform(pc, cc)
            ce, pe = pre.transform(pv, cv)
            pcas = {n: PCA(n_components=n, svd_solver='randomized', random_state=SEED).fit(pt) for n in [5, 15]}
            inner_audit.append({'inner': inner, 'train_ids': list(cc.index), 'test_ids': list(cv.index)})
            for task in ['survival', 'remission']:
                for name in MODELS:
                    for param_id, params in enumerate(grid(task, name)):
                        pca = pcas[params['components']] if 'components' in params else None
                        x, z = design(ct, pt, name, pca), design(ce, pe, name, pca)
                        try:
                            model = fit_estimator(task, name, params, x, cc)
                            score = (old.uno(old.outcomes(cc), old.outcomes(cv), model.predict(z)) if task == 'survival'
                                     else -brier_score_loss(old.cr1(cv), model.predict_proba(z)[:, 1]))
                            if not np.isfinite(score):
                                raise ValueError('Nonfinite tuning score')
                            rows.append({'inner': inner, 'task': task, 'model': name, 'param_id': param_id, 'score': score})
                        except (ValueError, ArithmeticError, RuntimeError) as error:
                            failures.append({'inner': inner, 'task': task, 'model': name, 'params': params, 'error': str(error)})
            print(f'Fold {fold}/5: inner {inner}/3 done', flush=True)
        pre = PoolPreprocessor().fit(pa, ca)
        ct, pt = pre.transform(pa, ca)
        ce, pe = pre.transform(pb, cb)
        tuning = pd.DataFrame(rows)
        metrics, predictions, choices, explanations, shap_checks, bundles = [], [], [], [], [], {}
        for task in ['survival', 'remission']:
            for name in MODELS:
                subset = tuning[tuning.task.eq(task) & tuning.model.eq(name)]
                candidates = subset.groupby('param_id').score.agg(['mean', 'count'])
                candidates = candidates[candidates['count'].eq(3)]
                if candidates.empty:
                    raise RuntimeError(f'No valid candidate: {fold}/{task}/{name}: {failures}')
                best = int(candidates['mean'].idxmax())
                params = grid(task, name)[best]
                pca = PCA(n_components=params['components'], svd_solver='randomized', random_state=SEED).fit(pt) if 'components' in params else None
                x, z = design(ct, pt, name, pca), design(ce, pe, name, pca)
                model = fit_estimator(task, name, params, x, ca, baseline=True)
                choices.append({'task': task, 'model': name, **params, 'inner_score': float(candidates.loc[best, 'mean'])})
                bundles[(task, name)] = {'model': model, 'pca': pca}
                pred = pd.DataFrame({'ID': cb.index, 'cohort': cb.cohort.to_numpy()})
                if task == 'survival':
                    pred['risk'] = model.predict(z)
                    survival = np.array([f([12., 24.]) for f in model.predict_survival_function(z)])
                    pred[['survival_12', 'survival_24']] = survival
                else:
                    pred['probability_CR1'] = model.predict_proba(z)[:, 1]
                collect_metrics(task, name, ca, cb, pred, metrics)
                predictions.append(pred.assign(task=task, model=name))
                nc = len(CLINICAL) if name == 'clinical' or name.endswith('combined') else 0
                names = CLINICAL if name == 'clinical' else (CLINICAL if nc else []) + pre.genes
                if name.startswith('forest'):
                    values, se, base, labels, individual = grouped_forest_shap(model, x, z, names, nc, task, SEED + fold)
                    original = np.column_stack([z[:, individual], np.full(len(z), np.nan)])
                    method = 'grouped_interventional_monte_carlo_32'
                    scale = 'RSF_risk' if task == 'survival' else 'probability_CR1'
                    np.savez_compressed(out / f'shap_{fold}_{task}_{name}.npz', values=values, standard_errors=se,
                                        names=np.array(labels), ids=np.array(cb.index), base=base)
                else:
                    values, base, original = linear_shap(model, x, z, ct, pt, ce, pe, name, pca)
                    se = np.zeros_like(values)
                    labels = names
                    method = 'exact_linear_interventional'
                    scale = 'Cox_linear_predictor' if task == 'survival' else 'log_odds_CR1'
                    np.savez_compressed(out / f'shap_{fold}_{task}_{name}.npz', values=values,
                                        names=np.array(labels), ids=np.array(cb.index), base=base)
                prediction_score = (model.predict(z) if task == 'survival' else
                                    model.predict_proba(z)[:, 1] if name.startswith('forest') else model.decision_function(z))
                shap_checks.append({'task': task, 'model': name, 'scale': scale, 'method': method,
                                    'max_additivity_error': float(np.max(abs(base + values.sum(axis=1) - prediction_score))),
                                    'mean_monte_carlo_se': float(se.mean())})
                for j, feature in enumerate(labels):
                    explanations.append({'task': task, 'model': name, 'feature': feature, 'method': method,
                                         'scale': scale, 'n': len(cb), 'mean_abs_shap': float(abs(values[:, j]).mean()),
                                         'mean_shap': float(values[:, j].mean()), 'mean_mc_se': float(se[:, j].mean())})
                # Compact local examples: top ten contributions for every held-out patient.
                local = []
                for i, patient in enumerate(cb.index):
                    for j in np.argsort(-abs(values[i]))[:10]:
                        local.append({'ID': patient, 'feature': labels[j], 'shap': values[i, j],
                                      'value_standardized': original[i, j], 'base': base, 'scale': scale,
                                      'monte_carlo_se': se[i, j]})
                old.csv(out / f'local_{fold}_{task}_{name}.csv', local)
                print(f'Fold {fold}/5: {task}/{name} evaluated and explained', flush=True)
            # Reference without predictors, fitted on the outer training patients only.
            pred = pd.DataFrame({'ID': cb.index, 'cohort': cb.cohort.to_numpy()})
            if task == 'survival':
                km = KaplanMeierFitter().fit(ca['OS [months]'], ca['Death Event'])
                pred['risk'] = 0.
                pred['survival_12'], pred['survival_24'] = float(km.predict(12)), float(km.predict(24))
            else:
                pred['probability_CR1'] = float(old.cr1(ca).mean())
            collect_metrics(task, 'null', ca, cb, pred, metrics)
            predictions.append(pred.assign(task=task, model='null'))
        result = {'manifest': manifest, 'pre': pre, 'models': bundles, 'metrics': metrics,
                  'predictions': pd.concat(predictions, ignore_index=True), 'choices': choices,
                  'tuning': rows, 'failures': failures, 'explanations': explanations, 'shap_checks': shap_checks,
                  'train_ids': list(ca.index), 'test_ids': list(cb.index), 'inner': inner_audit}
        joblib.dump(result, checkpoint, compress=3)
        results.append(result)
        print(f'Fold {fold}/5 saved', flush=True)
    for key in ['metrics', 'choices', 'tuning', 'failures', 'explanations', 'shap_checks']:
        old.csv(out / f'{key}.csv', [{'fold': f, **row} for f, result in enumerate(results, 1) for row in result[key]])
    old.csv(out / 'predictions.csv', pd.concat([r['predictions'].assign(fold=f) for f, r in enumerate(results, 1)]))
    old.jsave(out / 'audit_partitions.json', [{'fold': f, **{k: r[k] for k in ['train_ids', 'test_ids', 'inner']}}
                                           for f, r in enumerate(results, 1)])
    verify(out, c)
    print('All pooled folds complete and verified', flush=True)


def collect_metrics(task, name, train, test, pred, rows):
    for cohort in ['all', 'discovery', 'validation']:
        keep = np.ones(len(test), dtype=bool) if cohort == 'all' else test.cohort.eq(cohort).to_numpy()
        cc, pp = test.iloc[np.flatnonzero(keep)], pred.iloc[np.flatnonzero(keep)]
        # For cohort-specific IPCW use the corresponding training cohort.
        tc = train if cohort == 'all' else train.loc[train.cohort.eq(cohort)]
        values = (old.survival_metrics(old.outcomes(tc), cc, pp) if task == 'survival'
                  else old.remission_metrics(cc, pp))
        rows.append({'task': task, 'model': name, 'cohort': cohort, 'n': len(cc), **values})


def verify(out, c):
    audit = json.loads((out / 'audit_partitions.json').read_text())
    seen = []
    for fold in audit:
        a, b = set(fold['train_ids']), set(fold['test_ids'])
        assert not a & b and a | b == set(c.index)
        seen.extend(b)
        inner_seen = []
        for inner in fold['inner']:
            x, y = set(inner['train_ids']), set(inner['test_ids'])
            assert not x & y and x | y == a and not (x | y) & b
            inner_seen.extend(y)
        assert len(inner_seen) == len(a) and set(inner_seen) == a
    assert len(seen) == len(c) and set(seen) == set(c.index)
    pred = pd.read_csv(out / 'predictions.csv')
    assert len(pred) == len(c) * 2 * (len(MODELS) + 1)
    assert not pred.duplicated(['task', 'model', 'ID']).any()
    assert pred.groupby(['task', 'model']).size().eq(len(c)).all()
    s = pred[pred.task.eq('survival')]
    assert np.isfinite(s[['risk', 'survival_12', 'survival_24']]).all().all()
    assert s[['survival_12', 'survival_24']].ge(0).all().all() and s[['survival_12', 'survival_24']].le(1).all().all()
    assert (s.survival_24 <= s.survival_12 + 1e-10).all()
    assert pred.loc[pred.task.eq('remission'), 'probability_CR1'].between(0, 1).all()
    checks = pd.read_csv(out / 'shap_checks.csv')
    assert checks.max_additivity_error.lt(1e-6).all() and len(checks) == 5 * 2 * len(MODELS)
    old.jsave(out / 'verification.json', {'passed': True, 'patients': len(c), 'prediction_rows': len(pred),
                                        'outer_folds': 5, 'inner_folds': 15, 'shap_additivity_max': checks.max_additivity_error.max()})
