"""Report the three models without changing any fitted selection."""
from pathlib import Path
import json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent
REF=OUT.parent/'panel29_cox_20261125'
d=pd.read_csv(OUT/'comparaison_modeles.csv')
cols=['uno_cindex_36','harrell_cindex','brier_6','brier_12','brier_18','brier_24']
main=d.iloc[[3,0,1,2,4,5,6,7,8,9]].reset_index(drop=True)
assert len(main)==10
main.to_csv(OUT/'tableau_comparatif.csv',index=False,encoding='utf-8-sig')
fig,ax=plt.subplots(figsize=(16,6.2));ax.axis('off')
fig.text(.025,.95,'Germany | N = 252 | Overall survival',fontsize=17,weight='bold',color='#193447')
fig.text(.025,.895,'Same 29-protein panel + age, sex, ELN | Nested validation: 3 repeats × 5 outer × 3 inner folds',fontsize=11,color='#415563')
labels=main.model.str.replace('Clinical + 29 proteins / Survival boosting','Clinical + 29 proteins / Boosting',regex=False)
rows=[[labels.iloc[i]]+[f'{r[k]:.3f}' for k in cols] for i,r in main.iterrows()]
headers=['Model','Uno 36 m ↑','Harrell ↑','Brier 6 m ↓','Brier 12 m ↓','Brier 18 m ↓','Brier 24 m ↓']
tb=ax.table(cellText=rows,colLabels=headers,colWidths=[.40]+[.10]*6,cellLoc='center',bbox=[0,.18,1,.66])
tb.auto_set_font_size(False);tb.set_fontsize(10.5)
for (i,j),cell in tb.get_celld().items():
 cell.set_edgecolor('white');cell.set_linewidth(.7)
 if i==0:cell.set_facecolor('#193447');cell.set_text_props(color='white',weight='bold')
 else:
  cell.set_facecolor('#e8f1f7' if i<=4 else ('#f0f4f7' if i%2 else '#f9fafb'))
  if j==0:cell.set_text_props(ha='left');cell.PAD=.015
  if i==1:cell.set_text_props(weight='bold')
for j,k in enumerate(cols,1):
 vals=main[k].round(3);best=vals.max() if j<=2 else vals.min()
 for i,v in enumerate(vals,1):
  if v==best:tb[i,j].set_facecolor('#dcefeb');tb[i,j].set_text_props(color='#007c83',weight='bold')
fig.text(.025,.105,'The four panel29 models omit cohort as a predictor. Historical rows additionally include discovery/validation cohort.',fontsize=10,color='#415563')
fig.text(.025,.06,'Held-out fold means; higher C-index and lower Brier are better. Highlighting uses rounded scores, not significance tests.',fontsize=10,color='#415563')
plt.subplots_adjust(left=.025,right=.985,top=.9,bottom=.02)
fig.savefig(OUT/'comparaison_trois_modeles.png',dpi=180,facecolor='white');plt.close(fig)
metrics=pd.read_csv(OUT/'metrics_par_pli.csv')
ridge=pd.read_csv(REF/'metrics_par_pli.csv')
ridge=ridge[ridge.model.eq('panel29_clinical3')].set_index(['repeat','fold'])
diffs=[]
for _,r in metrics.iterrows():
 q=ridge.loc[(r['repeat'],r.fold)]
 diffs.append(dict(model=r.model,repeat=r['repeat'],fold=r.fold,**{k:r[k]-q[k] for k in cols}))
diffs=pd.DataFrame(diffs);diffs.to_csv(OUT/'differences_appariees_vs_cox.csv',index=False,encoding='utf-8-sig')
delta=diffs.groupby('model')[cols].mean()
verification=json.loads((OUT/'verification.json').read_text())
choices=pd.read_csv(OUT/'choices.csv')
reps=pd.read_csv(OUT/'scores_par_repetition.csv')
def table(frame):
 return '\n'.join(['| Modèle | Uno36 ↑ | Harrell ↑ | Brier6 ↓ | Brier12 ↓ | Brier18 ↓ | Brier24 ↓ |','|---|---:|---:|---:|---:|---:|---:|']+
 ['| '+str(r.model)+' | '+' | '.join(f'{r[k]:.3f}' for k in cols)+' |' for _,r in frame.iterrows()])
s='# Comparaison des trois modèles au Cox ridge — Allemagne\n\n'
s+='252 patients, 98 décès. Les quatre modèles panel29 utilisent les mêmes 29 protéines et les mêmes 4 colonnes cliniques (âge, sexe, ELN intermédiaire, ELN adverse). Aucune indicatrice de cohorte comme prédicteur. Normalisation protéique par plateforme allemande conservée, apprise sur entraînement uniquement.\n\n'
s+=table(main)+'\n\n'
s+='## Réglages et validation\n\n'
s+='Identiques partitions externes et internes archivées : 3 répétitions × 5 plis externes × 3 plis internes. Chaque famille est réglée séparément sur le Uno36 interne moyen, sans consultation des scores externes. Les entrées sont identiques ; Elastic Net peut donner un coefficient nul à certaines variables. Les grilles sont fixées dans PROTOCOLE.md et manifest.json avant calcul. Aucun élargissement des grilles après résultats.\n\n'
s+='Cox Elastic Net : mélange L1/L2 0.1/0.5/0.9, six fractions de alpha maximal propre à entraînement. Toutes les variables pénalisées. Boosting : perte Cox, arbres profondeur 1 ou 2, 100 ou 300 arbres, apprentissage 0.03 ou 0.1, feuille minimale 10, sous-échantillonnage 0.8. RSF : 200 arbres, huit configurations de feuille/profondeur/nombre de variables.\n\n'
s+='Les C-index sont calculés dans chaque pli ; les risques de modèles différents ne sont pas mélangés. Uno36 et Brier utilisent la censure apprise sur entraînement regroupé et une censure administrative à 48 mois, comme les références. Harrell conserve les durées complètes. Moyenne des 5 plis puis des 3 répétitions.\n\n'
s+='## Écarts descriptifs par rapport au Cox ridge panel29\n\n'
for name,r in delta.iterrows():
 s+=f'- {name} : delta Uno36 {r.uno_cindex_36:+.6f}, delta Harrell {r.harrell_cindex:+.6f}, delta Brier24 {r.brier_24:+.6f}.\n'
s+='\nUn delta positif est favorable pour les C-index, négatif pour Brier. Ces écarts ne sont pas des tests de supériorité. Les plis et répétitions sont dépendants. Choisir après coup la meilleure famille parmi ces résultats reste exploratoire.\n\n'
s+='## Limites et contrôles\n\n'
s+='Les références historiques hors panel29 incluent une indicatrice découverte/validation. Leur comparaison au panel29 ne mesure donc pas exclusivement un changement de méthode. Le fichier complet conserve aussi le Cox panel29 avec cohorte et le contrôle clinique sans cohorte. Les panels historiques ont en partie été sélectionnés sur ces cohortes ; les matrices publiées sont déjà imputées sur cohortes entières. Aucune nouvelle validation externe.\n\n'
s+=json.dumps(verification,indent=2,ensure_ascii=False)+'\n\n'
s+='Les prédictions et les six métriques du Cox ridge précédent ont été reproduites dans chacun des 15 plis. Les 29 protéines restent présentes dans chaque prétraitement ; les matrices comptent 33 variables. Pour chaque famille, un patient a exactement une prédiction hors entraînement par répétition. Les métriques ont été recalculées à partir des prédictions sauvegardées en mémoire avant export.\n\n'
s+='## Fichiers\n\nrun_models.py : calcul reproductible. manifest.json : grilles, versions et empreintes. choices.csv : paramètres retenus. predictions.csv : prédictions hors apprentissage. metrics_par_pli.csv et scores_par_repetition.csv : scores détaillés. differences_appariees_vs_cox.csv : écarts appariés. Les modèles par pli et prétraitements sont conservés en checkpoints. Aucun modèle de déploiement appris sur les 252 patients.\n'
(OUT/'SYNTHESE.md').write_text(s,encoding='utf-8')
print(main.to_string(index=False))
print('Verification',verification)
print('Delta vs Cox',delta.to_string())
print('Repeat scores',reps.to_string(index=False))
print('ElasticNet selected counts',choices[choices.model.eq('elastic_net')][['repeat','fold','nonzero_proteins']].to_string(index=False))
