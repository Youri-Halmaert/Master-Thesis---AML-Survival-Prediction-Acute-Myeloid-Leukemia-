"""Render repeated nested results without changing fitted models or thresholds."""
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
from lifelines import KaplanMeierFitter
from src.aml_optimisation import verify, MODEL_NAMES
from src.aml_pool import load_data
from src.aml_imputed_validation import csv, jsave, digest

OUT = ROOT / 'outputs/08_optimisation'
LABELS = {'previous_clinical': 'Clinique · contrôle précédent', 'clinical_linear': 'Clinique · linéaire optimisé',
          'clinical_forest': 'Clinique · forêt optimisée', 'mito_linear': 'Target proteins Mito-5 · linéaire',
          'mito_forest': 'Target proteins Mito-5 · forêt', 'therapeutic_linear': 'Target proteins BCL2/CD47 · linéaire',
          'therapeutic_forest': 'Target proteins BCL2/CD47 · forêt', 'pathways_linear': 'Scores de voies · linéaire',
          'pathways_forest': 'Scores de voies · forêt', 'pca_linear': 'PCA · linéaire', 'pca_forest': 'PCA · forêt',
          'inner_selected': 'Inner-selected strategy'}
METRICS = ['uno_cindex_36','harrell_cindex','brier_12','brier_24','auc','average_precision','brier','log_loss',
           'balanced_accuracy','sensitivity_CR1','specificity_no_CR1','balanced_accuracy_at_05','sensitivity_CR1_at_05','specificity_no_CR1_at_05']


def main():
    verify(ROOT)
    figures = OUT / 'figures'; figures.mkdir(exist_ok=True)
    metrics = pd.read_csv(OUT / 'metrics.csv')
    prior_path = ROOT / 'outputs/06_allemagne_pool/metrics.csv'
    prior = pd.read_csv(prior_path, keep_default_na=False, na_values=[''])
    previous = prior[prior.model.eq('clinical')].set_index(['task','fold','cohort']).sort_index()
    reproduced = metrics[metrics.model.eq('previous_clinical') & metrics.repeat.eq(1)].set_index(['task','fold','cohort']).sort_index()
    assert previous.index.equals(reproduced.index)
    shared = [k for k in METRICS if k in previous.columns]
    max_difference = float(np.nanmax(abs(previous[shared].to_numpy() - reproduced[shared].to_numpy())))
    assert max_difference < 1e-10, 'Historical clinical control was not reproduced'
    jsave(OUT / 'reference_reproduction.json', {'passed':True,'prior_metrics_sha256':digest(prior_path),
                                              'maximum_metric_difference':max_difference,'repeat':1})
    reps = metrics.groupby(['repeat','task','model','cohort'])[METRICS].mean().reset_index()
    reps.to_csv(OUT / 'scores_par_repetition.csv', index=False, encoding='utf-8-sig')
    summary = reps.groupby(['task','model','cohort'])[METRICS].mean().reset_index()
    summary.to_csv(OUT / 'comparaison_modeles.csv', index=False, encoding='utf-8-sig')
    differences = []
    for (task,cohort), frame in metrics.groupby(['task','cohort']):
        for name, group in frame.groupby('model'):
            refs = ['previous_clinical']
            if name != 'inner_selected' and name != 'previous_clinical':
                refs.append('clinical_' + name.rsplit('_',1)[1])
            for reference in dict.fromkeys(refs):
                a = group.set_index(['repeat','fold'])
                b = frame[frame.model.eq(reference)].set_index(['repeat','fold'])
                for metric in METRICS:
                    if a[metric].notna().all():
                        d = a[metric] - b[metric]
                        repeat_means = d.groupby(level='repeat').mean()
                        high = metric not in ['brier','brier_12','brier_24','log_loss']
                        differences.append({'task':task,'cohort':cohort,'model':name,'reference':reference,'metric':metric,
                                            'mean_difference':d.mean(),'min_repeat_difference':repeat_means.min(),
                                            'max_repeat_difference':repeat_means.max(),
                                            'better_repeats':int((repeat_means > 0).sum() if high else (repeat_means < 0).sum()),
                                            'better_folds':int((d > 0).sum() if high else (d < 0).sum()),'folds':len(d)})
    csv(OUT / 'differences_appariees.csv', differences)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    order = list(LABELS)
    fig, axes = plt.subplots(1,3,figsize=(21,8),layout='constrained')
    for ax, task, metric, title in zip(axes,['survival','remission','remission'],
                                     ['uno_cindex_36','auc','balanced_accuracy'],
                                     ['Survie · C-index Uno ↑','Rémission · AUC ↑','Rémission · exactitude équilibrée ↑']):
        for j,name in enumerate(order):
            rows = reps[reps.task.eq(task) & reps.model.eq(name) & reps.cohort.eq('all')]
            color = '#a55c27' if name=='inner_selected' else '#16847e' if 'clinical' not in name else '#68728c'
            ax.scatter(rows[metric],np.full(len(rows),j),color=color,alpha=.45,s=40)
            ax.scatter(rows[metric].mean(),j,color=color,marker='D',s=70)
        ax.set_yticks(range(len(order)),[LABELS[n] for n in order]); ax.invert_yaxis()
        ax.set_title(title); ax.grid(axis='x',alpha=.2)
    fig.suptitle('Optimisation · 252 patients · validation imbriquée répétée 3 × 5 × 3\nPoints : moyennes des répétitions ; losange : moyenne globale. Répétitions dépendantes.',fontsize=14)
    fig.savefig(figures / 'comparaison.png',dpi=150); plt.close(fig)
    remission = summary[summary.task.eq('remission') & summary.cohort.eq('all')].set_index('model').loc[order]
    fig, axes = plt.subplots(1,3,figsize=(19,7),layout='constrained')
    for ax,key,title in zip(axes,['balanced_accuracy','sensitivity_CR1','specificity_no_CR1'],
                            ['Exactitude équilibrée','Sensibilité : rémissions','Spécificité : non-rémissions']):
        for j,name in enumerate(order):
            row = remission.loc[name]
            ax.plot([row[key+'_at_05'],row[key]],[j,j],color='#b9c2cc')
            ax.scatter(row[key+'_at_05'],j,color='#8b929d',s=30,label='Seuil 0,5' if j==0 else None)
            ax.scatter(row[key],j,color='#16847e',marker='D',s=35,label='Seuil interne' if j==0 else None)
        ax.set_yticks(range(len(order)),[LABELS[n] for n in order]); ax.invert_yaxis(); ax.set_title(title)
        ax.set_xlim(-.03,1.03); ax.grid(axis='x',alpha=.2)
    handles, legend_labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc='outside lower center', ncol=2, frameon=False)
    fig.suptitle('Effet du seuil CR1 · mêmes probabilités, décisions différentes',fontsize=14)
    fig.savefig(figures / 'seuils_cr1.png',dpi=150); plt.close(fig)
    choices = pd.read_csv(OUT / 'choices.csv')
    selections = choices[choices.model.eq('inner_selected')].groupby(['task','selected_model']).size().reset_index(name='outer_folds_selected')
    selections.to_csv(OUT / 'selection_strategie.csv',index=False,encoding='utf-8-sig')
    weights = choices[choices.task.eq('remission') & ~choices.model.eq('inner_selected')].copy()
    weights['weight'] = weights.weight.fillna('none')
    weights.groupby(['model','weight']).size().reset_index(name='outer_folds').to_csv(OUT / 'poids_classes_retenus.csv',index=False,encoding='utf-8-sig')
    predictions = pd.read_csv(OUT / 'predictions.csv')
    _,clinical = load_data(ROOT)
    calibration=[]
    for (repeat,task,model), frame in predictions.groupby(['repeat','task','model']):
        for cohort in ['all','discovery','validation']:
            sub = frame if cohort=='all' else frame[frame.cohort.eq(cohort)]
            for horizon in ([12,24] if task=='survival' else [None]):
                key = f'survival_{horizon}' if horizon else 'probability_CR1'
                order_indices = np.argsort(sub[key].to_numpy(),kind='stable')
                for group, positions in enumerate(np.array_split(order_indices,3),1):
                    selected=sub.iloc[positions]; cc=clinical.loc[selected.ID]
                    observed = (float(KaplanMeierFitter().fit(cc['OS [months]'],cc['Death Event']).predict(horizon))
                                if horizon else float(cc.CR1.eq('CR1').mean()))
                    calibration.append({'repeat':repeat,'task':task,'model':model,'cohort':cohort,'horizon':horizon,
                                        'group':group,'n':len(cc),'predicted':selected[key].mean(),'observed':observed})
    csv(OUT / 'calibration_descriptive.csv',calibration)
    try: failures=pd.read_csv(OUT / 'failures.csv'); nfail=len(failures)
    except pd.errors.EmptyDataError: nfail=0
    scores=summary[summary.cohort.eq('all')].set_index(['task','model'])
    lines=['# Optimisation contrôlée des modèles allemands','',
           '252 patients, 3 répétitions de validation imbriquée 5 × 3. Toutes les représentations incluent '
           'âge, sexe, ELN et origine de cohorte. Les résultats restent exploratoires après plusieurs analyses '
           'sur les mêmes données ; aucune validation externe indépendante.', '',
           '## Résultats moyens', '',
           'Moyennes des plis puis des répétitions. Les répétitions utilisent les mêmes patients et ne sont pas indépendantes. '
           'La rémission est sélectionnée sur le Brier interne ; son seuil est réglé séparément pour l’exactitude équilibrée.', '',
           '| Modèle | C-index survie ↑ | Brier survie 24 mois ↓ | AUC CR1 ↑ | Brier CR1 ↓ | Exactitude équilibrée CR1 ↑ |',
           '|---|---:|---:|---:|---:|---:|']
    for name in list(LABELS):
        s,r=scores.loc[('survival',name),:],scores.loc[('remission',name),:]
        lines.append(f'| {LABELS[name]} | {s.uno_cindex_36:.3f} | {s.brier_24:.3f} | {r.auc:.3f} | {r.brier:.3f} | {r.balanced_accuracy:.3f} |')
    lines += ['', '![Comparaison](figures/comparaison.png)', '', '## Lecture des résultats', '']
    for task,metric,ascending in [('survival','uno_cindex_36',False),('remission','brier',True)]:
        candidates=summary[summary.task.eq(task)&summary.cohort.eq('all')&~summary.model.eq('inner_selected')]
        best=candidates.sort_values(metric,ascending=ascending).iloc[0]
        control=scores.loc[(task,'previous_clinical'),:]
        strategy=scores.loc[(task,'inner_selected'),:]
        lines.append(f'- {"Survie" if task=="survival" else "Rémission"} : meilleure moyenne descriptive '
                     f'**{LABELS[best.model]}**, {metric}={best[metric]:.3f} ; contrôle précédent={control[metric]:.3f}. '
                     f'La stratégie choisissant aussi le modèle dans les plis internes obtient {strategy[metric]:.3f}.')
    ps,cs=scores.loc[('survival','pca_linear'),:],scores.loc[('survival','previous_clinical'),:]
    rf,rc=scores.loc[('survival','therapeutic_forest'),:],scores.loc[('survival','clinical_forest'),:]
    cr=scores.loc[('remission','clinical_linear'),:]
    lines += [f'- PCA + Cox améliore le classement des risques (C-index {ps.uno_cindex_36:.3f} contre '
              f'{cs.uno_cindex_36:.3f}), mais son Brier à 24 mois est moins bon ({ps.brier_24:.3f} contre '
              f'{cs.brier_24:.3f}). Ce n’est donc pas une amélioration globale des prédictions de survie.',
              f'- BCL2/CD47 + forêt améliore la forêt clinique seule : C-index {rf.uno_cindex_36:.3f} contre '
              f'{rc.uno_cindex_36:.3f} ; Brier à 24 mois {rf.brier_24:.3f} contre {rc.brier_24:.3f}. '
              'L’amplitude reste modeste et nécessite une confirmation indépendante.',
              f'- Pour la même logistique clinique optimisée, passer de 0,5 au seuil interne augmente '
              f'l’exactitude équilibrée de {cr.balanced_accuracy_at_05:.3f} à {cr.balanced_accuracy:.3f}. '
              f'La spécificité pour les non-rémissions passe de {cr.specificity_no_CR1_at_05:.3f} à '
              f'{cr.specificity_no_CR1:.3f}, au prix d’une sensibilité pour les rémissions passant de '
              f'{cr.sensitivity_CR1_at_05:.3f} à {cr.sensitivity_CR1:.3f}. Les probabilités et l’AUC sont inchangées.',
              f'- La pondération balanced a été retenue dans {int(weights.weight.eq("balanced").sum())} '
              f'des {len(weights)} choix CR1 enregistrés (contrôle inclus). Cela décrit la sélection au Brier '
              'sur cette grille, sans conclure que la pondération serait toujours inutile.',
              '- La sélection automatique de la famille/représentation reste instable et ne dépasse pas '
              'le contrôle clinique sur les scores moyens de classement et de probabilités. Multiplier '
              'les essais ne garantit pas une meilleure généralisation.']
    lines += ['', 'Le meilleur modèle observé après comparaison n’est pas automatiquement un modèle validé. '
              'Consulter les différences appariées contre la clinique de même famille et leur variation entre répétitions.', '',
              '## Seuil de rémission', '',
              'Les probabilités sont choisies selon le Brier interne. Le seuil est ensuite déterminé à partir des '
              'prédictions hors apprentissage des trois plis internes. Aucun patient test externe ne participe '
              'au réglage. L’AUC et le Brier ne changent pas lorsqu’on change uniquement le seuil. Le contrôle '
              'clinique historique reste à 0,5.', '', '![Seuils](figures/seuils_cr1.png)', '',
              '## Ce qui a été testé', '',
              '- Cox ridge/logistique avec les mêmes grilles de pénalisation pour clinique et représentations enrichies.',
              '- Forêts cliniques seules et enrichies, avec réglage de la profondeur, taille des feuilles et max_features. '
              '100 arbres dans tous ces essais, contre 200 dans les étapes antérieures ; les comparaisons de famille '
              'utilisent les contrôles réentraînés ici.',
              '- Pondération de classes balanced ou absence de pondération pour tous les nouveaux classifieurs CR1.',
              '- PCA à 2,5,10,15,25 composantes ; axes standardisés dans l’entraînement. La grille PCA + forêt '
              'est une recherche conjointe limitée, documentée dans le protocole.',
              '- Target proteins : panel Mito-5 et BCL2/CD47, conservés séparément.',
              '- Trois scores de moyenne des protéines standardisées de voies Reactome prédéfinies : '
              'transport respiratoire d’électrons, apoptose, reformation du pore nucléaire. '
              'Ce sont des résumés d’abondance, pas des mesures directes d’activité de voie.', '',
              '## Contrôles et limites', '',
              f'- {nfail} échecs numériques internes documentés ; candidats retenus valides dans les trois plis internes.',
              '- Première répétition identique aux partitions de 06 ; toutes les autres méthodes sont évaluées sur les mêmes patients par pli.',
              f'- Reproduction du contrôle clinique de 06 vérifiée : écart numérique maximal {max_difference:.2e}.',
              '- Prétraitement, PCA, scores, paramètres et seuils appris sans les patients externes des plis.',
              '- La sélection des panels de l’article sur ces mêmes cohortes et l’imputation publiée sur les cohortes complètes restent des limites.',
              '- Les cohortes diffèrent par leur technologie et fréquence de CR1 ; seulement cinq non-rémissions dans l’ancienne validation. '
              'Les résultats par cohorte sont exportés et peuvent être instables.',
              '- Les essais répétés après consultation des scores précédents ne remplacent pas une nouvelle cohorte de validation. '
              'Aucun intervalle de confiance n’est calculé en traitant les quinze plis comme indépendants.', '',
              '## Fichiers', '',
              '- `comparaison_modeles.csv`, `scores_par_repetition.csv`, `differences_appariees.csv` : performances et stabilité.',
              '- `predictions.csv`, `calibration_descriptive.csv` : prédictions hors entraînement et calibration.',
              '- `choices.csv`, `selection_strategie.csv`, `poids_classes_retenus.csv` : modèles, paramètres et seuils.',
              '- `threshold_training.csv` : probabilités internes utilisées pour choisir les seuils, avec identifiants.',
              '- `pathway_membership.csv` : listes Reactome et couverture protéomique.',
              '- `audit_partitions.json`, `verification.json`, `manifest.json`, `tuning.csv`, `failures.csv` : audit et contrôles.',
              '- `repeat_*_fold_*.joblib` : modèles de chaque pli et prétraitements. Aucun modèle final de déploiement.', '']
    (OUT/'SYNTHESE.md').write_text('\n'.join(lines),encoding='utf8')
    jsave(OUT/'report_manifest.json',{'report_code':digest(Path(__file__)),'metrics':digest(OUT/'metrics.csv'),'predictions':digest(OUT/'predictions.csv')})
    print(summary[summary.cohort.eq('all')][['task','model','uno_cindex_36','auc','brier','balanced_accuracy','specificity_no_CR1']].to_string(index=False))


if __name__=='__main__': main()
