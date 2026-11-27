"""Create scientific figures, readable summary and executed results notebook."""
from pathlib import Path
import json,sys,os
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
for key,sub in [('JUPYTER_RUNTIME_DIR','runtime'),('JUPYTER_CONFIG_DIR','config'),('IPYTHONDIR','ipython'),('MPLCONFIGDIR','matplotlib')]:
    folder=ROOT/'.jupyter_runtime'/sub;folder.mkdir(parents=True,exist_ok=True)
    os.environ[key]=str(folder)
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import nbformat
from nbclient import NotebookClient
from src.aml_imputed_validation import digest
from src.aml_model_labels import LABELS

OUT=ROOT/'outputs/09_chine_modeles'
FIG=OUT/'figures';FIG.mkdir(exist_ok=True)
scores=pd.read_csv(OUT/'comparaison_modeles.csv',keep_default_na=False,na_values=[''])
labels={(pr,model):label[0].replace(' · ',' / ') for pr in [6,7,8] for model,label in LABELS.items()}
plt.rcParams.update({'font.size':9,'figure.dpi':140})
fig,axes=plt.subplots(1,4,figsize=(20,7),sharey=True)
models=sorted(scores.loc[scores.protocol.eq(8),'model'].unique())
for j,ep in enumerate(['OS','EFS']):
    z=scores[scores.endpoint.eq(ep)&scores.protocol.eq(8)].set_index('model').reindex(models)
    for k,metric in enumerate(['uno_cindex_36','brier_24']):
        ax=axes[j*2+k];y=np.arange(len(models))
        ax.scatter(z[metric],y,color='#236893',s=38)
        ax.axvline(z.loc['previous_clinical',metric],color='#777777',linestyle='--',linewidth=1)
        ax.set_yticks(y,[labels[(8,n)] for n in models]);ax.grid(axis='x',alpha=.2)
        ax.set_title(f'{ep} : '+('Uno à 36 mois (plus élevé = mieux)' if k==0 else 'Brier à 24 mois (plus faible = mieux)'))
axes[0].invert_yaxis();fig.suptitle('Chine : modèles optimisés, moyenne de trois répétitions',fontsize=14)
fig.text(.5,.01,'Trait pointillé : contrôle clinique précédent. Les répétitions utilisent les mêmes 374 patients.',ha='center')
fig.tight_layout(rect=[0,.04,1,.95]);fig.savefig(FIG/'comparaison_optimisation.png');plt.close(fig)

shap=pd.read_csv(OUT/'shap_summary.csv',keep_default_na=False,na_values=[''])
for ep in ['OS','EFS']:
    selected=['target_mito_panel_5_linear','target_mito_panel_5_forest','target_therapeutic_targets_2_linear','target_therapeutic_targets_2_forest']
    fig,axes=plt.subplots(2,2,figsize=(13,9))
    for ax,model in zip(axes.flat,selected):
        z=shap[shap.endpoint.eq(ep)&shap.model.eq(model)].nlargest(9,'mean_abs_shap').sort_values('mean_abs_shap')
        ax.barh(z.gene,z.mean_abs_shap,color='#467B95');ax.set_title(labels[(7,model)],fontsize=10)
        ax.set_xlabel('SHAP absolu moyen (échelle propre au modèle)')
    fig.suptitle(f'{ep} : Target proteins, explications hors entraînement',fontsize=14)
    fig.tight_layout(rect=[0,0,1,.96]);fig.savefig(FIG/f'shap_targets_{ep}.png');plt.close(fig)

v=json.loads((OUT/'verification.json').read_text(encoding='utf8'))
text=['# Modèles de survie dans la cohorte chinoise','',
      '374 patients, 10 016 groupes de protéines. OS et EFS analysées séparément. '
      'La rémission CR1 est absente : aucun score AUC/Brier CR1, seuil, sensibilité ou spécificité CR1 ne peut être calculé.',
      '',f"{v['complete_rows']}/52 lignes modèle–critère complètes. {v['prediction_rows']} prédictions hors entraînement. "
      'Moyennes des partitions, puis des répétitions. Les résultats sont une validation interne chinoise, pas un transfert des modèles allemands.','']
for ep in ['OS','EFS']:
    z=scores[scores.endpoint.eq(ep)&scores.protocol.eq(8)].copy()
    text += [f'## {ep} : analyse optimisée','', '| Modèle | Uno 36 mois | Harrell | Brier 12 mois | Brier 24 mois |','|---|---:|---:|---:|---:|']
    for _,r in z.iterrows():
        vals=' | '.join(f'{r[k]:.3f}' if pd.notna(r[k]) else 'n.a.' for k in ['uno_cindex_36','harrell_cindex','brier_12','brier_24'])
        text.append(f"| {labels[(8,r.model)]} | {vals} |")
    ref=z[z.model.eq('previous_clinical')].iloc[0]
    valid=z[z.status.eq('ok')]
    if len(valid):
        top=valid.loc[valid.uno_cindex_36.idxmax()]
        text+=['',f"Meilleure concordance descriptive : {labels[(8,top.model)]} (Uno {top.uno_cindex_36:.3f}, contrôle clinique {ref.uno_cindex_36:.3f}). "
               'Ce classement après observation ne constitue pas une validation indépendante du meilleur modèle.']
    text+=['']
text+=['## Interprétation et limites','',
       '- Comparer les modèles au sein du même critère et protocole. La calibration et la concordance sont distinctes.',
       '- EFS ne remplace pas la rémission CR1. Les sous-groupes allemands exploration/validation ne sont pas créés artificiellement.',
       '- Les sept protéines cibles sont présentes. Les scores de voies sont des scores d’abondance, pas d’activité.',
       '- Les données chinoises ont été corrigées des lots en amont sur la cohorte entière. Ce traitement ne peut être réestimé à l’intérieur des plis.',
       '- Pas de validation externe indépendante. Cohortes, populations et nombres de protéines différents entre pays.',
       '- Les échecs numériques sont consignés. Aucun candidat non convergé n’est retenu.',
       '', '## Fichiers','',
       'comparaison_modeles.csv : 52 lignes. metrics.csv : partitions. predictions.csv : prédictions hors entraînement. '
       'differences_appariees.csv : écarts entre modèles optimisés et contrôles. shap_summary.csv : explications 06/07. '
       'calibration_descriptive.csv : tertiles par répétition. PROTOCOLE_09_CHINE_MODELES.md : plan et adaptations.']
(OUT/'SYNTHESE.md').write_text('\n'.join(text)+'\n',encoding='utf8')
cells=[nbformat.v4.new_markdown_cell('# Modèles chinois comparables aux analyses allemandes\nOS et EFS, 374 patients. CR1 indisponible.'),
 nbformat.v4.new_code_cell("from pathlib import Path\nimport json\nimport pandas as pd\nfrom IPython.display import display, Markdown, Image\nOUT=Path.cwd()/'outputs/09_chine_modeles'\ndisplay(Markdown((OUT/'SYNTHESE.md').read_text(encoding='utf8')))"),
 nbformat.v4.new_code_cell("scores=pd.read_csv(OUT/'comparaison_modeles.csv',keep_default_na=False,na_values=[''])\nfor ep in ['OS','EFS']:\n    display(scores[scores.endpoint.eq(ep)].round(3))\ndisplay(Image(filename=str(OUT/'figures/comparaison_optimisation.png')))"),
 nbformat.v4.new_markdown_cell('## Stabilité et calibration\nLes répétitions sont dépendantes. Les écarts min/max ne sont pas des intervalles de confiance.'),
 nbformat.v4.new_code_cell("display(pd.read_csv(OUT/'differences_appariees.csv').round(4))\ndisplay(pd.read_csv(OUT/'calibration_descriptive.csv').round(3))"),
 nbformat.v4.new_code_cell("for ep in ['OS','EFS']:\n    display(Image(filename=str(OUT/f'figures/shap_targets_{ep}.png')))\ndisplay(pd.read_csv(OUT/'pca_variance.csv').round(3))"),
 nbformat.v4.new_code_cell("display(json.loads((OUT/'verification.json').read_text(encoding='utf8')))\ndisplay(pd.read_csv(OUT/'pathway_membership.csv').groupby('pathway').size())")]
nb=nbformat.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}})
NotebookClient(nb,timeout=300,resources={'metadata':{'path':str(ROOT)}}).execute()
nbformat.write(nb,ROOT/'09_chine_modeles.ipynb')
source='\n\n'.join(('# %% [markdown]\n'+'\n'.join('# '+l for l in c.source.splitlines())) if c.cell_type=='markdown' else '# %%\n'+c.source for c in cells)
(ROOT/'09_chine_modeles.py').write_text(source+'\n',encoding='utf8')
(OUT/'report_manifest.json').write_text(json.dumps({'sha256':{f:digest(OUT/f) for f in ['comparaison_modeles.csv','predictions.csv','metrics.csv','verification.json','SYNTHESE.md']},'notebook_executed':True},indent=2),encoding='utf8')
print('Figures, synthèse et notebook exécuté créés.')
