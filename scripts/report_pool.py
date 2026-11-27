"""Render saved pooled predictions; does not train or select a model."""
from pathlib import Path
import sys
import json
import joblib
import os
import numpy as np
import pandas as pd
os.environ.setdefault('MPLCONFIGDIR', str(Path(__file__).resolve().parents[1] / '.jupyter_runtime/matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.aml_pool import load_data, verify
from src.aml_imputed_validation import csv, jsave

OUT = ROOT / 'outputs/06_allemagne_pool'
LABELS = {'null': 'Sans prédicteurs', 'clinical': 'Clinique + cohorte',
          'linear_proteomic': 'Linéaire · protéines', 'linear_combined': 'Linéaire · combiné',
          'pca_proteomic': 'PCA · protéines', 'pca_combined': 'PCA · combiné',
          'forest_proteomic': 'Forêt · protéines', 'forest_combined': 'Forêt · combiné'}


def main():
    _, clinical = load_data(ROOT)
    verify(OUT, clinical)
    figures = OUT / 'figures'
    figures.mkdir(exist_ok=True)
    metrics = pd.read_csv(OUT / 'metrics.csv', keep_default_na=False, na_values=[''])
    assert set(metrics.model) == set(LABELS)
    keys = ['task', 'model', 'cohort']
    columns = [x for x in metrics if x not in keys + ['fold', 'n']]
    summary = metrics.groupby(keys)[columns].mean().reset_index()
    summary.to_csv(OUT / 'comparaison_modeles.csv', index=False, encoding='utf-8-sig')
    differences = []
    for (task, cohort), frame in metrics.groupby(['task', 'cohort']):
        reference = frame[frame.model.eq('clinical')].set_index('fold')
        for name, group in frame.groupby('model'):
            group = group.set_index('fold')
            for metric in columns:
                if group[metric].notna().all():
                    delta = group[metric] - reference[metric]
                    differences.append({'task': task, 'cohort': cohort, 'model': name, 'metric': metric,
                                        'mean_difference_vs_clinical': delta.mean(),
                                        'sd_fold_differences': delta.std(), 'n_folds': len(delta)})
    csv(OUT / 'differences_appariees.csv', differences)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), layout='constrained')
    order = list(LABELS)
    for ax, task, metric, title in zip(axes, ['survival', 'remission', 'remission'],
                                     ['uno_cindex_36', 'auc', 'brier'],
                                     ['Survie · C-index Uno à 36 mois ↑', 'Rémission · AUC ↑', 'Rémission · Brier ↓']):
        for j, name in enumerate(order):
            group = metrics[metrics.task.eq(task) & metrics.cohort.eq('all') & metrics.model.eq(name)]
            color = '#16847e' if 'forest' in name else '#5b66b0' if 'pca' in name else '#747c87'
            ax.scatter(group[metric], np.full(len(group), j), color=color, alpha=.4, s=25)
            ax.scatter(group[metric].mean(), j, color=color, marker='D', s=65)
        ax.set_yticks(range(len(order)), [LABELS[n] for n in order])
        ax.invert_yaxis(); ax.set_title(title); ax.grid(axis='x', alpha=.2)
    fig.suptitle('Allemagne regroupée · 252 patients · validation interne imbriquée\nPoints : 5 plis ; losange : moyenne. Pas de validation externe.', fontsize=13)
    fig.savefig(figures / 'comparaison.png', dpi=160); plt.close(fig)
    explanations = pd.read_csv(OUT / 'explanations.csv')
    important = []
    for (task, name), group in explanations.groupby(['task', 'model']):
        rows = []
        for feature, sub in group.groupby('feature'):
            rows.append({'task': task, 'model': name, 'feature': feature,
                         'mean_abs_shap': np.average(sub.mean_abs_shap, weights=sub.n),
                         'mean_mc_se': np.average(sub.mean_mc_se, weights=sub.n),
                         'n_folds_present': sub.fold.nunique(), 'n_patients_explained': sub.n.sum(),
                         'scale': sub.scale.iloc[0], 'method': sub.method.iloc[0]})
        frame = pd.DataFrame(rows).sort_values('mean_abs_shap', ascending=False)
        important.extend(frame.to_dict('records'))
        if name == 'clinical':
            continue
        top = frame.head(20).iloc[::-1]
        fig, ax = plt.subplots(figsize=(9, 7), layout='constrained')
        forest = name.startswith('forest')
        labels = [f'{r.feature} ({r.n_folds_present}/5 plis)' if forest else r.feature for r in top.itertuples()]
        ax.barh(labels, top.mean_abs_shap, color='#16847e' if forest else '#5b66b0')
        ax.set_xlabel('Moyenne de |SHAP| · ' + top.scale.iloc[0])
        ax.set_title(f'{"Survie" if task == "survival" else "Rémission"} · {LABELS[name]}\n' +
                     ('Jeu par groupes ; moyenne conditionnelle aux plis où le groupe existe' if forest else 'SHAP exact dans l’espace des protéines · patients hors entraînement'))
        fig.savefig(figures / f'shap_{task}_{name}.png', dpi=150); plt.close(fig)
    csv(OUT / 'shap_resume.csv', important)
    cohort_rows = clinical.groupby('cohort').agg(n=('CR1', 'size'), deaths=('Death Event', 'sum'),
                                                CR1=('CR1', lambda x: x.eq('CR1').sum()))
    cohort_rows.to_csv(OUT / 'effectifs_cohortes.csv', encoding='utf-8-sig')
    predictions = pd.read_csv(OUT / 'predictions.csv', keep_default_na=False, na_values=[''])
    assert set(predictions.model) == set(LABELS)
    assert predictions.groupby(['task', 'model']).size().eq(252).all()
    calibration = []
    for (task, model), frame in predictions.groupby(['task', 'model']):
        for cohort in ['all', 'discovery', 'validation']:
            sub = frame if cohort == 'all' else frame[frame.cohort.eq(cohort)]
            horizons = [12, 24] if task == 'survival' else [None]
            for horizon in horizons:
                key = f'survival_{horizon}' if horizon else 'probability_CR1'
                order = np.argsort(sub[key].to_numpy(), kind='stable')
                for group, positions in enumerate(np.array_split(order, 3), 1):
                    selected = sub.iloc[positions]
                    cc = clinical.loc[selected.ID]
                    observed = (float(KaplanMeierFitter().fit(cc['OS [months]'], cc['Death Event']).predict(horizon))
                                if horizon else float(cc.CR1.eq('CR1').mean()))
                    calibration.append({'task': task, 'model': model, 'cohort': cohort, 'horizon': horizon,
                                        'group': group, 'n': len(cc), 'predicted': selected[key].mean(),
                                        'observed': observed, 'n_at_risk': int(cc['OS [months]'].ge(horizon).sum()) if horizon else None})
    csv(OUT / 'calibration_descriptive.csv', calibration)
    checks = pd.read_csv(OUT / 'shap_checks.csv')
    choices = pd.read_csv(OUT / 'choices.csv')
    pca_rows = []
    for fold in range(1, 6):
        bundle = joblib.load(OUT / f'fold_{fold}.joblib')
        for (task, name), item in bundle['models'].items():
            if item['pca'] is not None:
                pca_rows.append({'fold': fold, 'task': task, 'model': name,
                                 'components': item['pca'].n_components_,
                                 'training_explained_variance_ratio': item['pca'].explained_variance_ratio_.sum()})
    csv(OUT / 'pca_variance.csv', pca_rows)
    failures = pd.read_csv(OUT / 'failures.csv')
    lines = ['# Allemagne regroupée : PCA, forêts et SHAP', '',
             '252 patients (177 découverte + 75 ancienne validation), 3 823 protéines appariées. '
             'Analyse exploratoire après consultation des résultats précédents : aucune validation externe indépendante.', '',
             'Validation imbriquée 5 × 3, mêmes patients test pour toutes les méthodes. '
             'Normalisation par cohorte apprise exclusivement sur l’entraînement ; âge, sexe, ELN et origine de cohorte dans les modèles cliniques/combinés.', '',
             '## Performances internes', '',
             'Moyennes non pondérées des cinq plis ; les scores ne sont pas directement comparables à ceux des anciens 177 patients. '
             'Plus haut est meilleur pour C-index/AUC ; plus bas est meilleur pour Brier.', '',
             '| Modèle | C-index Uno survie | Brier survie 24 mois | AUC CR1 | Brier CR1 |',
             '|---|---:|---:|---:|---:|']
    all_scores = summary[summary.cohort.eq('all')].set_index(['task', 'model'])
    for name, label in LABELS.items():
        s, r = all_scores.loc[('survival', name), :], all_scores.loc[('remission', name), :]
        lines.append(f'| {label} | {s.uno_cindex_36:.3f} | {s.brier_24:.3f} | {r.auc:.3f} | {r.brier:.3f} |')
    lines += ['', '![Comparaison](figures/comparaison.png)', '', '## Lecture des résultats', '']
    lines.append(f'{len(failures)} réglages internes ont échoué numériquement et ont été exclus. '
                 'Chaque réglage retenu a réussi les trois plis internes correspondants. Les échecs sont détaillés dans `failures.csv`.')
    for task, metric, ascending in [('survival', 'uno_cindex_36', False), ('remission', 'brier', True)]:
        rows = summary[summary.task.eq(task) & summary.cohort.eq('all')].sort_values(metric, ascending=ascending)
        best = rows.iloc[0]
        lines.append(f'- {"Survie" if task == "survival" else "Rémission"} : meilleure moyenne observée pour '
                     f'**{LABELS[best.model]}** ({metric}={best[metric]:.3f}). '
                     'Ce classement descriptif sur ces plis ne démontre pas une supériorité reproductible.')
    clinical_survival = all_scores.loc[('survival', 'clinical'), :]
    pca_survival = all_scores.loc[('survival', 'pca_combined'), :]
    lines.append(f'- PCA + clinique : différence moyenne de C-index contre clinique '
                 f'{pca_survival.uno_cindex_36 - clinical_survival.uno_cindex_36:+.3f}. '
                 'Le Cox PCA pénalise également les coefficients cliniques ; cet écart ne peut donc pas '
                 'être attribué uniquement à l’ajout des protéines.')
    for name in ['forest_proteomic', 'forest_combined']:
        result = all_scores.loc[('remission', name), :]
        lines.append(f'- {LABELS[name]} en rémission, seuil fixé à 0,5 : sensibilité '
                     f'{result.sensitivity_CR1:.3f}, spécificité {result.specificity_no_CR1:.3f}. '
                     'Ces valeurs doivent accompagner l’AUC : le déséquilibre des classes peut conduire '
                     'à prédire la rémission pour presque tous les patients. Aucun seuil n’est ajusté sur les tests.')
    lines += ['', '## Explications SHAP', '',
              'Les modèles linéaires, y compris PCA + Cox/logistique, sont expliqués exactement dans '
              'l’espace original des prédicteurs standardisés. Pour PCA, la composition linéaire est '
              'réexprimée en coefficients protéiques. Un SHAP positif augmente le prédicteur Cox '
              '(risque) ou les log-odds de rémission, selon la tâche.', '',
              'Les forêts utilisent un jeu de Shapley par groupes : 15 protéines repérées dans les arbres '
              'd’entraînement, chaque variable clinique séparément et un bloc OTHER_PROTEINS_GROUP. '
              '32 permutations/donneurs donnent une approximation avec erreur standard Monte Carlo. '
              'Le bloc résiduel ne peut pas être interprété comme une protéine ; ses membres et les '
              '15 protéines peuvent changer d’un pli à l’autre. Le résumé indique le nombre de plis '
              'et de patients concernés. Les amplitudes ne se comparent pas entre échelles de modèles.', '',
              f'Erreur maximale d’additivité : {checks.max_additivity_error.max():.2e}. '
              'L’additivité vérifie la reconstruction du score, pas la précision de chaque attribution Monte Carlo.', '',
              '## Limites', '',
              '- Les profils CR1 diffèrent fortement : découverte 125/177 ; ancienne validation 70/75. '
              'Les scores par cohorte sont indispensables ; la spécificité de CR1 sur l’ancienne validation '
              'est très incertaine avec seulement cinq non-rémissions.',
              '- Une normalisation par cohorte ne garantit pas l’harmonisation de deux technologies. '
              'Le modèle dépend de la cohorte connue ; sa généralisation à une troisième cohorte reste à tester.',
              '- Imputation publiée sur les cohortes entières et définition/version ELN externe conservées comme limites.',
              '- Petit effectif, nombreux prédicteurs ; plis d’entraînement recouvrants ; pas de test de significativité naïf sur cinq plis.',
              '- SHAP décrit les modèles, sans causalité ni preuve de biomarqueur ; les protéines corrélées limitent l’interprétation.', '',
              '## Fichiers', '',
              '- `comparaison_modeles.csv` : scores globaux et séparés par cohorte.',
              '- `differences_appariees.csv` : différences sur les mêmes plis contre la référence clinique.',
              '- `calibration_descriptive.csv` : probabilités hors entraînement par tertiles et observations (Kaplan–Meier pour la survie).',
              '- `predictions.csv`, `audit_partitions.json`, `verification.json` : prédictions et contrôles.',
              '- `choices.csv`, `tuning.csv`, `failures.csv` : réglages et éventuels échecs numériques.',
              '- `pca_variance.csv` : nombre de composantes retenues et variance expliquée sur l’entraînement.',
              '- `shap_resume.csv`, `shap_checks.csv`, `shap_*.npz`, `local_*.csv` : explications globales et locales.',
              '- `fold_*.joblib` : prétraitement et modèles des cinq plis ; aucun modèle final de déploiement.', '']
    (OUT / 'SYNTHESE.md').write_text('\n'.join(lines), encoding='utf8')
    print(summary[summary.cohort.eq('all')].to_string(index=False))


if __name__ == '__main__':
    main()
