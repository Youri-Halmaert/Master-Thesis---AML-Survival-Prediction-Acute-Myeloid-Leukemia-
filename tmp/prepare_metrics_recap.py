import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sources = [('08', '08_optimisation/comparaison_modeles.csv', 3), ('07', '07_target_proteins/comparison_summary.csv', 1), ('06', '06_allemagne_pool/comparaison_modeles.csv', 1)]
survival = ['uno_cindex_36', 'harrell_cindex', 'brier_12', 'brier_24']
remission = ['auc', 'average_precision', 'brier', 'log_loss', 'balanced_accuracy', 'sensitivity_CR1', 'specificity_no_CR1']
fixed = ['balanced_accuracy_at_05', 'sensitivity_CR1_at_05', 'specificity_no_CR1_at_05']
labels = {
'null': ('Référence sans prédicteur', 'Référence'),
'clinical': ('Clinique', 'Clinique'),
'linear_proteomic': ('Protéome seul · linéaire', 'Protéome'),
'linear_combined': ('Clinique + protéome · linéaire', 'Clinique + protéome'),
'pca_proteomic': ('Protéome seul · PCA + linéaire', 'Protéome'),
'pca_combined': ('Clinique + protéome · PCA + linéaire', 'Clinique + protéome'),
'forest_proteomic': ('Protéome seul · random forest', 'Protéome'),
'forest_combined': ('Clinique + protéome · random forest', 'Clinique + protéome'),
'previous_clinical': ('Clinique · protocole précédent', 'Clinique'),
'inner_selected': ('Sélection du modèle en validation interne', 'Sélection interne'),
}
for prefix, name, category in [('clinical', 'Clinique', 'Clinique'), ('mito', 'Clinique + Mito (5)', 'Target proteins'), ('therapeutic', 'Clinique + BCL2/CD47', 'Target proteins'), ('pathways', 'Clinique + voies biologiques', 'Voies biologiques'), ('pca', 'Clinique + PCA du protéome', 'Clinique + protéome')]:
    for family, family_name in [('linear', 'linéaire'), ('forest', 'random forest')]:
        labels[f'{prefix}_{family}'] = (f'{name} · {family_name}', category)
for panel, name in [('mito_panel_5', 'Mito (5)'), ('therapeutic_targets_2', 'BCL2/CD47')]:
    for family, name_f in [('linear','linéaire'), ('pca','PCA + linéaire'), ('forest','random forest')]:
        labels[f'target_{panel}_{family}'] = (f'Clinique + {name} · {name_f}', 'Target proteins')
cohorts = {'all': 'Toutes', 'discovery': 'Exploration', 'validation': 'Validation (intégrée)'}
counts = {'all':252, 'discovery':177, 'validation':75}
out = {'Survie': [], 'Remission': [], 'models': [], 'sources': []}
seen = set()
for protocol, source, reps in sources:
    out['sources'].append([protocol, source])
    with (ROOT/'outputs'/source).open(encoding='utf-8-sig', newline='') as f:
        records = list(csv.DictReader(f))
    records = [r for r in records if protocol != '07' or r['model'].startswith('target_')]
    records.sort(key=lambda r: (['all','discovery','validation'].index(r['cohort']), r['model'], r['task']))
    for r in records:
        model, cohort, task = r['model'], r['cohort'], r['task']
        key = (protocol, model, cohort, task)
        assert key not in seen
        seen.add(key)
        name, category = labels[model]
        base = [protocol, name, category, cohorts[cohort], counts[cohort], reps]
        keys = survival if task == 'survival' else remission
        vals = [float(r[k]) if r[k] else None for k in keys]
        assert all(v is not None for v in vals), key
        if task == 'remission':
            vals += [float(r[k]) if r.get(k) else float(r[base_key]) for k, base_key in zip(fixed, remission[-3:])]
            vals += ['Interne optimisé' if protocol == '08' and model != 'previous_clinical' else 'Fixe : 0,5']
        out['Survie' if task == 'survival' else 'Remission'].append(base + vals + [model])
    for model in sorted(set(r['model'] for r in records)):
        out['models'].append([protocol, model, labels[model][0]])
assert len(out['models']) == 26
assert len(out['Survie']) == len(out['Remission']) == 78
(ROOT/'tmp/metrics_recap.json').write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding='utf-8')
print('26 variantes, 78 lignes survie, 78 lignes rémission. Valeurs sources conservées.')
