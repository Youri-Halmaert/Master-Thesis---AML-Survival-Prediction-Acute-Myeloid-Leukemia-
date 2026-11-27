"""Report article target panels alongside unchanged step-06 comparators."""
from pathlib import Path
import sys
import os
import json
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.jupyter_runtime/matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from src.aml_targets import PANELS, LABELS, FAMILIES, verify
from src.aml_imputed_validation import csv, digest, jsave

OUT = ROOT / 'outputs/07_target_proteins'
PRIOR = ROOT / 'outputs/06_allemagne_pool'
FAMILY_LABELS = {'linear': 'Linéaire', 'pca': 'PCA', 'forest': 'Forêt'}


def main():
    verify(ROOT)
    figures = OUT / 'figures'
    figures.mkdir(exist_ok=True)
    current = pd.read_csv(OUT / 'metrics.csv')
    previous = pd.read_csv(PRIOR / 'metrics.csv', keep_default_na=False, na_values=[''])
    previous['category'] = previous.model.map(lambda x: 'Clinical' if x == 'clinical' else 'No predictors' if x == 'null' else 'All proteins')
    previous['panel'] = ''
    previous['family'] = previous.model.str.split('_').str[0]
    all_metrics = pd.concat([previous, current], ignore_index=True)
    all_metrics.to_csv(OUT / 'comparison_folds.csv', index=False, encoding='utf-8-sig')
    metric_columns = ['uno_cindex_36', 'harrell_cindex', 'brier_12', 'brier_24', 'auc', 'average_precision',
                      'brier', 'log_loss', 'balanced_accuracy', 'sensitivity_CR1', 'specificity_no_CR1']
    summary = all_metrics.groupby(['task', 'model', 'category', 'panel', 'family', 'cohort'], dropna=False)[metric_columns].mean().reset_index()
    summary.to_csv(OUT / 'comparison_summary.csv', index=False, encoding='utf-8-sig')
    labels = {'clinical': 'Clinical + cohort', 'linear_combined': 'All proteins · linear',
              'pca_combined': 'All proteins · PCA', 'forest_combined': 'All proteins · forest'}
    for panel in PANELS:
        short = 'Mito-5' if panel == 'mito_panel_5' else 'BCL2/CD47'
        for family in FAMILIES:
            labels[f'target_{panel}_{family}'] = f'Target proteins · {short} · {FAMILY_LABELS[family]}'
    order = list(labels)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(1, 2, figsize=(15, 7), layout='constrained')
    for ax, task, metric, title in zip(axes, ['survival', 'remission'], ['uno_cindex_36', 'auc'],
                                     ['Survie · C-index Uno 36 mois ↑', 'Rémission · AUC ↑']):
        for j, name in enumerate(order):
            sub = all_metrics[all_metrics.task.eq(task) & all_metrics.model.eq(name) & all_metrics.cohort.eq('all')]
            color = '#16847e' if 'mito_panel' in name else '#b16931' if 'therapeutic' in name else '#626cae' if name == 'clinical' else '#808792'
            ax.scatter(sub[metric], np.full(len(sub), j), alpha=.4, color=color, s=25)
            ax.scatter(sub[metric].mean(), j, color=color, marker='D', s=65)
        ax.set_yticks(range(len(order)), [labels[n] for n in order]); ax.invert_yaxis()
        ax.set_title(title); ax.grid(axis='x', alpha=.2)
    fig.suptitle('Clinical + Target proteins · 252 patients\nMême validation interne imbriquée ; points = plis, losange = moyenne', fontsize=13)
    fig.savefig(figures / 'comparison.png', dpi=160); plt.close(fig)
    differences = []
    for (task, cohort), group in all_metrics.groupby(['task', 'cohort']):
        for model in current.model.unique():
            tested = group[group.model.eq(model)].set_index('fold')
            family = tested.family.iloc[0]
            for ref in ['clinical', family + '_combined']:
                reference = group[group.model.eq(ref)].set_index('fold')
                for metric in metric_columns:
                    if tested[metric].notna().all():
                        delta = tested[metric] - reference[metric]
                        higher = metric not in ['brier', 'brier_12', 'brier_24', 'log_loss']
                        differences.append({'task': task, 'cohort': cohort, 'model': model, 'reference': ref,
                                            'metric': metric, 'mean_difference': delta.mean(), 'sd_fold_difference': delta.std(),
                                            'better_folds': int((delta > 0).sum() if higher else (delta < 0).sum()), 'n_folds': len(delta)})
    csv(OUT / 'paired_differences.csv', differences)
    explanations = pd.read_csv(OUT / 'explanations.csv')
    shap_rows = []
    for (task, model), group in explanations.groupby(['task', 'model']):
        rows = []
        for feature, sub in group.groupby('feature'):
            rows.append({'task': task, 'model': model, 'feature': feature,
                         'mean_abs_shap': np.average(sub.mean_abs_shap, weights=sub.n),
                         'mean_mc_se': np.average(sub.mean_mc_se, weights=sub.n), 'n_folds': sub.fold.nunique(),
                         'scale': sub.scale.iloc[0], 'method': sub.method.iloc[0]})
        shap_rows.extend(rows)
        top = pd.DataFrame(rows).sort_values('mean_abs_shap')
        fig, ax = plt.subplots(figsize=(9, 5), layout='constrained')
        ax.barh(top.feature, top.mean_abs_shap, color='#16847e' if 'mito_panel' in model else '#b16931')
        ax.set_xlabel('Moyenne de |SHAP| · ' + top.scale.iloc[0])
        ax.set_title(f'{"Survie" if task == "survival" else "Rémission"} · {labels[model]}\nPatients hors entraînement')
        fig.savefig(figures / f'shap_{task}_{model}.png', dpi=150); plt.close(fig)
    csv(OUT / 'shap_summary.csv', shap_rows)
    try:
        failures = pd.read_csv(OUT / 'failures.csv')
        nfail = len(failures)
    except pd.errors.EmptyDataError:
        nfail = 0
    global_scores = summary[summary.cohort.eq('all')].set_index(['task', 'model'])
    lines = ['# Clinical + Target proteins', '',
             'Deux panels de protéines cités dans l’article, ajoutés à âge, sexe, ELN et origine de cohorte. '
             '252 patients allemands regroupés ; mêmes cinq partitions externes et quinze partitions internes que l’étape 06.', '',
             '- **Target proteins — Mito panel — 5 proteins** : CYRIB (FAM49B dans les fichiers), CSK, NUP88, TPR, MRPL19. '
             'Panel réduit de la figure 4D, et non la signature complète de 31 protéines.',
             '- **Target proteins — Therapeutic targets — BCL2/CD47** : deux cibles thérapeutiques nommées dans l’article. '
             'Ces modèles prédisent OS/CR1 enregistrés ; ils ne prédisent pas une réponse à venetoclax ou à un traitement anti-CD47.', '',
             'Toutes les protéines ont une accession UniProt commune vérifiée entre les cohortes. '
             'Les cinq marqueurs Mito ne sont pas tous des cibles thérapeutiques : Target proteins est ici le nom de catégorie analytique.', '',
             '## Comparaison interne', '',
             'Moyennes des cinq plis. Plus haut est meilleur pour C-index/AUC ; plus bas pour Brier. '
             'Toutes les lignes de ce tableau incluent la clinique et l’indicatrice de cohorte.', '',
             '| Catégorie et modèle | C-index survie | Brier survie 24 mois | AUC CR1 | Brier CR1 |',
             '|---|---:|---:|---:|---:|']
    for model in order:
        s, r = global_scores.loc[('survival', model), :], global_scores.loc[('remission', model), :]
        lines.append(f'| {labels[model]} | {s.uno_cindex_36:.3f} | {s.brier_24:.3f} | {r.auc:.3f} | {r.brier:.3f} |')
    lines += ['', '![Comparaison](figures/comparison.png)', '', '## Résultats descriptifs', '']
    for task, metric, ascending in [('survival', 'uno_cindex_36', False), ('remission', 'brier', True)]:
        candidates = summary[summary.task.eq(task) & summary.cohort.eq('all') & summary.category.eq('Target proteins')]
        best = candidates.sort_values(metric, ascending=ascending).iloc[0]
        reference = global_scores.loc[(task, 'clinical'), :]
        lines.append(f'- {"Survie" if task == "survival" else "Rémission"} : meilleure moyenne parmi les nouveaux panels pour '
                     f'**{labels[best.model]}**, {metric} = {best[metric]:.3f}, contre {reference[metric]:.3f} pour la clinique. '
                     'Ce classement après comparaison de plusieurs modèles est descriptif, pas une preuve de supériorité.')
    lines += ['', f'{nfail} échecs numériques internes enregistrés. Les candidats retenus ont réussi les trois plis internes.', '',
              '## Interprétation et limites', '',
              '- Les protéines Mito ont été sélectionnées et interprétées par l’article sur ces mêmes cohortes. '
              'Une liste fixée avant les nouveaux scores ne rend donc pas cette analyse indépendante de la sélection publiée.',
              '- Le panel Mito servait à classer Mito/non-Mito dans l’article. Il est testé ici sur deux autres critères, survie et CR1.',
              '- Aucune validation externe indépendante ne reste après regroupement. Les scores séparés par cohorte sont exportés ; '
              'la rémission dans l’ancienne validation comporte seulement cinq non-rémissions.',
              '- PCA porte uniquement sur les protéines du panel. Conserver les 2 ou 5 composantes correspond à une rotation '
              'sans réduction de dimension. Cox PCA pénalise aussi la clinique, contrairement au Cox Elastic Net combiné : '
              'une différence de score ne peut pas être attribuée aux seules protéines.',
              '- La référence clinique est un Cox en survie et une logistique en CR1. Il n’y a pas de forêt clinique seule '
              'dans cette comparaison : un écart forêt ciblée versus référence clinique peut aussi dépendre de la famille de modèle.',
              '- Normalisation par cohorte sur l’entraînement seulement ; l’imputation publiée sur les cohortes entières et '
              'l’hétérogénéité des technologies restent des limites.',
              '- SHAP décrit les modèles hors apprentissage : exact pour les prédicteurs linéaires, Monte Carlo à 32 chemins '
              'pour les forêts. Tous les prédicteurs sont individuels ici (2 ou 5 protéines + clinique). '
              'Les erreurs Monte Carlo sont enregistrées et l’additivité est contrôlée. Ce ne sont pas des effets causaux.', '',
              '## Fichiers', '',
              '- `target_proteins.csv` : liste, synonymes, accessions et origine dans l’article.',
              '- `comparison_summary.csv`, `comparison_folds.csv`, `paired_differences.csv` : scores et comparaisons appariées.',
              '- `predictions.csv`, `audit_partitions.json`, `verification.json` : prédictions hors entraînement et contrôles.',
              '- `choices.csv`, `tuning.csv`, `failures.csv`, `pca_variance.csv` : réglages et variance PCA.',
              '- `shap_summary.csv`, `shap_checks.csv`, `shap_*.npz` : explications globales et locales.',
              '- `fold_*.joblib` : modèles et prétraitements des cinq plis.', '',
              'Source : article local The proteogenomic subtypes of acute myeloid leukemia, figure 4D (page PDF 10), '
              'résumé/introduction, résultats sur CD47 et STAR Methods. '
              'Synonyme CYRIB/FAM49B : https://www.ncbi.nlm.nih.gov/gene/51571.', '']
    (OUT / 'SYNTHESE.md').write_text('\n'.join(lines), encoding='utf8')
    jsave(OUT / 'comparison_provenance.json', {'prior_metrics_sha256': digest(PRIOR / 'metrics.csv'),
                                            'new_metrics_sha256': digest(OUT / 'metrics.csv'),
                                            'report_code_sha256': digest(Path(__file__))})
    print(summary[summary.cohort.eq('all') & summary.model.isin(order)][['task', 'model', 'uno_cindex_36', 'auc', 'brier']].to_string(index=False))


if __name__ == '__main__':
    main()
