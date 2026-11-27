"""Frozen article panels, added to clinical predictors on step-06 splits."""
from pathlib import Path
import json
import importlib.metadata
import joblib
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.metrics import brier_score_loss
from src import aml_pool as pool
from src import aml_imputed_validation as old

PANELS = {'mito_panel_5': ['FAM49B', 'CSK', 'NUP88', 'TPR', 'MRPL19'],
          'therapeutic_targets_2': ['BCL2', 'CD47']}
ACCESSIONS = {'FAM49B': 'Q9NUQ9', 'CSK': 'P41240', 'NUP88': 'Q99567', 'TPR': 'P12270',
              'MRPL19': 'P49406', 'BCL2': 'P10415', 'CD47': 'Q08722'}
LABELS = {'mito_panel_5': 'Mito panel — 5 proteins', 'therapeutic_targets_2': 'Therapeutic targets — BCL2/CD47'}
FAMILIES = ['linear', 'pca', 'forest']


def parameters(task, family, panel):
    if family != 'pca':
        return pool.grid(task, family + '_combined')
    counts = [1, 2, 3, 5] if panel == 'mito_panel_5' else [1, 2]
    key, values = ('alpha', [10., 1.]) if task == 'survival' else ('C', [.1, 1.])
    return [{'components': n, key: v} for n in counts for v in values]


def select(rows, task, family):
    frame = pd.DataFrame(rows)
    subset = frame[frame.task.eq(task) & frame.family.eq(family)]
    scores = subset.groupby('param_id').score.agg(['mean', 'count'])
    scores = scores[scores['count'].eq(3)]
    if scores.empty:
        raise RuntimeError(f'No fully valid candidate for {task}/{family}')
    best = int(scores['mean'].idxmax())
    return best, float(scores.loc[best, 'mean'])


def individual_forest_shap(model, train, test, task, seed, paths=32):
    """Small-panel Monte Carlo Shapley: every input is one player."""
    predict = model.predict if task == 'survival' else lambda z: model.predict_proba(z)[:, 1]
    rng = np.random.default_rng(seed)
    samples = np.empty((paths, len(test), test.shape[1]))
    bases = []
    for rep in range(paths):
        current = np.tile(train[rng.integers(len(train))], (len(test), 1))
        order = rng.permutation(test.shape[1])
        batch = [current.copy()]
        for feature in order:
            current[:, feature] = test[:, feature]
            batch.append(current.copy())
        scores = predict(np.vstack(batch)).reshape(test.shape[1] + 1, len(test))
        samples[rep][:, order] = np.diff(scores, axis=0).T
        bases.append(scores[0, 0])
    values, base = samples.mean(axis=0), float(np.mean(bases))
    np.testing.assert_allclose(base + values.sum(axis=1), predict(test), atol=1e-7, rtol=1e-7)
    return values, samples.std(axis=0, ddof=1) / np.sqrt(paths), base


def run(root):
    root = Path(root)
    out = root / 'outputs/07_target_proteins'
    out.mkdir(parents=True, exist_ok=True)
    prior = root / 'outputs/06_allemagne_pool'
    p, c = pool.load_data(root)
    audit = json.loads((prior / 'audit_partitions.json').read_text())
    old_manifest = json.loads((prior / 'manifest.json').read_text())
    if old_manifest['code'] != old.digest(root / 'src/aml_pool.py'):
        raise RuntimeError('Step-06 implementation changed')
    source = root / 'outputs/04_impute_sexe_remission_validation'
    for name, sha in old_manifest['inputs'].items():
        assert old.digest(source / name) == sha
    mapping = pd.read_csv(source / 'correspondance_proteines.csv').set_index('gene')
    panel_rows = []
    for panel, genes in PANELS.items():
        for gene in genes:
            assert gene in p.columns and ACCESSIONS[gene] in mapping.loc[gene, 'shared_canonical_accessions'].split(';')
            panel_rows.append({'category': 'Target proteins', 'panel': panel, 'panel_label': LABELS[panel],
                               'article_gene': 'CYRIB' if gene == 'FAM49B' else gene, 'data_gene': gene,
                               'shared_accession': ACCESSIONS[gene],
                               'source': 'Figure 4D, PDF page 10' if panel == 'mito_panel_5' else 'Abstract/introduction (BCL2), results (CD47)'})
    old.csv(out / 'target_proteins.csv', panel_rows)
    manifest = {'seed': pool.SEED, 'patients': len(c), 'panels': PANELS, 'external_validation': False,
                'prior_manifest': old.digest(prior / 'manifest.json'), 'prior_audit': old.digest(prior / 'audit_partitions.json'),
                'article': old.digest(root / 'The proteogenomic subtypes of acute myleoid leukemia -main.pdf'),
                'protocol': old.digest(root / 'PROTOCOLE_07_TARGET_PROTEINS.md'),
                'code': {f: old.digest(root / f) for f in ['src/aml_targets.py', 'src/aml_pool.py', 'src/aml_imputed_validation.py']},
                'versions': {n: importlib.metadata.version(n) for n in ['numpy', 'pandas', 'scikit-learn', 'scikit-survival']}}
    if (out / 'manifest.json').exists():
        assert json.loads((out / 'manifest.json').read_text()) == manifest, 'Stale run'
    old.jsave(out / 'manifest.json', manifest)
    results = []
    for split in audit:
        fold = split['fold']
        a, b = split['train_ids'], split['test_ids']
        assert not set(a) & set(b) and set(a) | set(b) == set(c.index)
        checkpoint = out / f'fold_{fold}.joblib'
        if checkpoint.exists():
            result = joblib.load(checkpoint)
            assert result['manifest'] == manifest
            results.append(result)
            continue
        rows, failures, metrics, predictions, choices, explanations, checks, models, variance = [], [], [], [], [], [], [], {}, []
        for panel, genes in PANELS.items():
            print(f'Fold {fold}/5: {panel} tuning', flush=True)
            tuning = []
            for inner in split['inner']:
                ia, ib = inner['train_ids'], inner['test_ids']
                assert not set(ia) & set(ib) and set(ia) | set(ib) == set(a)
                pre = pool.PoolPreprocessor().fit(p.loc[ia, genes], c.loc[ia])
                ct, pt = pre.transform(p.loc[ia, genes], c.loc[ia])
                ce, pe = pre.transform(p.loc[ib, genes], c.loc[ib])
                pcas = {n: PCA(n_components=n, svd_solver='full').fit(pt) for n in range(1, pt.shape[1] + 1)}
                for task in ['survival', 'remission']:
                    for family in FAMILIES:
                        name = family + '_combined'
                        for param_id, params in enumerate(parameters(task, family, panel)):
                            try:
                                if 'components' in params and params['components'] not in pcas:
                                    raise ValueError('PCA exceeds variable training proteins')
                                pca = pcas[params['components']] if 'components' in params else None
                                x, z = pool.design(ct, pt, name, pca), pool.design(ce, pe, name, pca)
                                model = pool.fit_estimator(task, name, params, x, c.loc[ia])
                                score = (old.uno(old.outcomes(c.loc[ia]), old.outcomes(c.loc[ib]), model.predict(z))
                                         if task == 'survival' else -brier_score_loss(old.cr1(c.loc[ib]), model.predict_proba(z)[:, 1]))
                                assert np.isfinite(score)
                                tuning.append({'task': task, 'family': family, 'inner': inner['inner'], 'param_id': param_id, 'score': score})
                            except (ValueError, RuntimeError, ArithmeticError) as error:
                                failures.append({'panel': panel, 'task': task, 'family': family, 'inner': inner['inner'],
                                                 'params': params, 'error': str(error)})
            rows.extend([{'panel': panel, **r} for r in tuning])
            pre = pool.PoolPreprocessor().fit(p.loc[a, genes], c.loc[a])
            ct, pt = pre.transform(p.loc[a, genes], c.loc[a])
            ce, pe = pre.transform(p.loc[b, genes], c.loc[b])
            for task in ['survival', 'remission']:
                for family in FAMILIES:
                    name = family + '_combined'
                    model_id = f'target_{panel}_{family}'
                    param_id, score = select(tuning, task, family)
                    params = parameters(task, family, panel)[param_id]
                    pca = PCA(n_components=params['components'], svd_solver='full').fit(pt) if 'components' in params else None
                    x, z = pool.design(ct, pt, name, pca), pool.design(ce, pe, name, pca)
                    model = pool.fit_estimator(task, name, params, x, c.loc[a], baseline=True)
                    choices.append({'task': task, 'panel': panel, 'family': family, 'model': model_id, 'inner_score': score, **params})
                    models[(task, model_id)] = {'pre': pre, 'pca': pca, 'model': model}
                    if pca is not None:
                        variance.append({'task': task, 'panel': panel, 'components': pca.n_components_,
                                         'training_explained_variance': pca.explained_variance_ratio_.sum()})
                    pred = pd.DataFrame({'ID': b, 'cohort': c.loc[b, 'cohort'].to_numpy()})
                    if task == 'survival':
                        pred['risk'] = model.predict(z)
                        pred[['survival_12', 'survival_24']] = np.array([f([12., 24.]) for f in model.predict_survival_function(z)])
                    else:
                        pred['probability_CR1'] = model.predict_proba(z)[:, 1]
                    current_metrics = []
                    pool.collect_metrics(task, model_id, c.loc[a], c.loc[b], pred, current_metrics)
                    metrics.extend([{'category': 'Target proteins', 'panel': panel, 'family': family, **r} for r in current_metrics])
                    predictions.append(pred.assign(task=task, model=model_id, category='Target proteins', panel=panel, family=family))
                    labels = pool.CLINICAL + ['CYRIB' if g == 'FAM49B' else g for g in pre.genes]
                    if family == 'forest':
                        values, se, base = individual_forest_shap(model, x, z, task, pool.SEED + fold)
                        scale = 'RSF_risk' if task == 'survival' else 'probability_CR1'
                        method = 'individual_interventional_monte_carlo_32'
                        explained = model.predict(z) if task == 'survival' else model.predict_proba(z)[:, 1]
                    else:
                        values, base, _ = pool.linear_shap(model, x, z, ct, pt, ce, pe, name, pca)
                        se = np.zeros_like(values)
                        scale = 'Cox_linear_predictor' if task == 'survival' else 'log_odds_CR1'
                        method = 'exact_linear_interventional'
                        explained = model.predict(z) if task == 'survival' else model.decision_function(z)
                    error = float(np.max(abs(base + values.sum(axis=1) - explained)))
                    assert error < 1e-6
                    checks.append({'task': task, 'model': model_id, 'max_additivity_error': error, 'method': method, 'scale': scale})
                    np.savez_compressed(out / f'shap_{fold}_{task}_{model_id}.npz', values=values, standard_errors=se,
                                        names=np.array(labels), ids=np.array(b), base=base)
                    for j, feature in enumerate(labels):
                        explanations.append({'task': task, 'model': model_id, 'panel': panel, 'family': family,
                                             'feature': feature, 'n': len(b), 'mean_abs_shap': abs(values[:, j]).mean(),
                                             'mean_shap': values[:, j].mean(), 'mean_mc_se': se[:, j].mean(), 'scale': scale, 'method': method})
                    print(f'Fold {fold}/5: {panel}/{task}/{family} complete', flush=True)
        result = {'manifest': manifest, 'train_ids': a, 'test_ids': b, 'metrics': metrics, 'choices': choices,
                  'predictions': pd.concat(predictions), 'tuning': rows, 'failures': failures, 'explanations': explanations,
                  'shap_checks': checks, 'pca_variance': variance, 'models': models}
        joblib.dump(result, checkpoint, compress=3)
        results.append(result)
    for key in ['metrics', 'choices', 'tuning', 'failures', 'explanations', 'shap_checks', 'pca_variance']:
        old.csv(out / f'{key}.csv', [{'fold': fold, **row} for fold, r in enumerate(results, 1) for row in r[key]])
    pred = pd.concat([r['predictions'].assign(fold=f) for f, r in enumerate(results, 1)], ignore_index=True)
    old.csv(out / 'predictions.csv', pred)
    old.jsave(out / 'audit_partitions.json', audit)
    verify(root)


def verify(root):
    root = Path(root)
    out, prior = root / 'outputs/07_target_proteins', root / 'outputs/06_allemagne_pool'
    pred = pd.read_csv(out / 'predictions.csv')
    audit = json.loads((out / 'audit_partitions.json').read_text())
    assert audit == json.loads((prior / 'audit_partitions.json').read_text())
    expected = {f'target_{p}_{f}' for p in PANELS for f in FAMILIES}
    assert set(pred.model) == expected and set(pred.task) == {'survival', 'remission'}
    assert len(pred) == 252 * len(expected) * 2 and not pred.duplicated(['task', 'model', 'ID']).any()
    for split in audit:
        for _, sub in pred[pred.fold.eq(split['fold'])].groupby(['task', 'model']):
            assert set(sub.ID) == set(split['test_ids'])
    s = pred[pred.task.eq('survival')]
    assert np.isfinite(s[['risk', 'survival_12', 'survival_24']]).all().all()
    assert s[['survival_12', 'survival_24']].ge(0).all().all() and s[['survival_12', 'survival_24']].le(1).all().all()
    assert s.survival_24.le(s.survival_12 + 1e-10).all()
    assert pred.loc[pred.task.eq('remission'), 'probability_CR1'].between(0, 1).all()
    checks = pd.read_csv(out / 'shap_checks.csv')
    assert len(checks) == 60 and checks.max_additivity_error.lt(1e-6).all()
    old.jsave(out / 'verification.json', {'passed': True, 'patients': 252, 'prediction_rows': len(pred),
                                        'identical_step06_splits': True, 'shap_max_error': checks.max_additivity_error.max()})
