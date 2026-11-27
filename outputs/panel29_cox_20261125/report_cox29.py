import json
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent
d=pd.read_csv(OUT/'comparaison_modeles.csv')
cols=['uno_cindex_36','harrell_cindex','brier_6','brier_12','brier_18','brier_24']
headers=['Model','Uno 36 m ↑','Harrell ↑','Brier 6 m ↓','Brier 12 m ↓','Brier 18 m ↓','Brier 24 m ↓']
main=d.iloc[:7]
fig,ax=plt.subplots(figsize=(15,4.6));ax.axis('off')
fig.text(.025,.94,'Germany | N = 252 | Overall survival',fontsize=17,weight='bold',color='#193447')
fig.text(.025,.875,'New model: age, sex, ELN + 29 proteins · Nested validation: 3 × 5 × 3',fontsize=11,color='#415563')
rows=[[r.model]+[f'{r[k]:.3f}' for k in cols] for _,r in main.iterrows()]
tb=ax.table(cellText=rows,colLabels=headers,colWidths=[.37]+[.105]*6,cellLoc='center',bbox=[0,.20,1,.63])
tb.auto_set_font_size(False);tb.set_fontsize(11)
for (i,j),cell in tb.get_celld().items():
 cell.set_edgecolor('#ffffff');cell.set_linewidth(.7)
 if i==0:cell.set_facecolor('#193447');cell.set_text_props(color='white',weight='bold')
 else:
  cell.set_facecolor('#eef4f7' if i%2 else '#f8fafb')
  if j==0:cell.set_text_props(ha='left');cell.PAD=.015
  if i==1:cell.set_text_props(weight='bold');cell.set_facecolor('#d9eaf3')
for j,k in enumerate(cols,1):
 values=main[k].round(3);best=values.max() if j<=2 else values.min()
 for i,v in enumerate(values,1):
  if v==best:tb[i,j].set_facecolor('#dcefeb');tb[i,j].set_text_props(color='#007c83',weight='bold')
fig.text(.025,.12,'Historical rows additionally include a discovery/validation cohort indicator; the new primary model does not.',fontsize=10,color='#415563')
fig.text(.025,.065,'Means of held-out fold scores. Higher C-index and lower Brier are better. Best rounded values highlighted.',fontsize=10,color='#415563')
plt.subplots_adjust(left=.025,right=.985,top=.9,bottom=.03)
fig.savefig(OUT/'comparaison_panel29.png',dpi=180,facecolor='white');plt.close(fig)
reps=pd.read_csv(OUT/'scores_par_repetition.csv')
choices=pd.read_csv(OUT/'choices.csv')
ver=json.loads((OUT/'verification.json').read_text())
def table(frame):
 return '\n'.join(['| Modèle | Uno36 ↑ | Harrell ↑ | Brier6 ↓ | Brier12 ↓ | Brier18 ↓ | Brier24 ↓ |',
 '|---|---:|---:|---:|---:|---:|---:|']+
 ['| '+str(r.model)+' | '+' | '.join(f'{r[k]:.3f}' for k in cols)+' |' for _,r in frame.iterrows()])
text='# Cox clinique + 29 protéines — Allemagne\n\n'
text+='252 patients, 98 décès. Modèle principal : âge, sexe, ELN et 29 protéines individuelles, sans PCA ni indicatrice de cohorte. Cox ridge, toutes les variables pénalisées.\n\n'
text+=table(d)+'\n\n'
text+='## Comparabilité\n\nLes six références incluent cohort_validation (0 : découverte, 177 patients ; 1 : validation, 75 patients). Le modèle principal demandé ne la contient pas. La variante à 29 protéines avec cohorte et le contrôle clinique sans cohorte sont fournis pour comparer des modèles à ajustement identique. La normalisation protéique par plateforme allemande est conservée, même dans le modèle sans prédicteur de cohorte.\n\n'
text+='Mêmes partitions externes et internes que le protocole 08 : 3 répétitions × 5 plis externes × 3 plis internes. Alpha parmi 100, 10, 1, 0.1, 0.01, sélectionné uniquement par Uno36 interne. Les 29 protéines sont conservées dans chaque entraînement. Moyennes des scores des plis puis des répétitions. Le modèle principal possède 33 coefficients (âge, sexe, deux indicatrices ELN, 29 protéines).\n\n'
text+='## Résultats et limites\n\n'
new=d.iloc[0];pca=d.iloc[1];clinical=d.iloc[8]
text+=f'Le modèle principal atteint Uno36 {new.uno_cindex_36:.6f} et Harrell {new.harrell_cindex:.6f}. Son écart Uno36 avec PCA/Cox est {new.uno_cindex_36-pca.uno_cindex_36:+.6f}, très faible descriptivement. Les quatre Brier sont inférieurs à ceux de PCA/Cox, mais les Brier 6/12/18 restent moins bons que le meilleur modèle historique correspondant.\n\n'
text+=f'À clinique identique sans cohorte, le passage du Cox clinique au Cox avec 29 protéines fait passer Uno36 de {clinical.uno_cindex_36:.6f} à {new.uno_cindex_36:.6f}. Aucun test de supériorité statistique ni intervalle de confiance naïf sur plis dépendants.\n\n'
text+='Analyse exploratoire interne. La sélection bibliographique actuelle vient après plusieurs explorations ; une partie des anciens panels vient de publications sur ces mêmes cohortes. Les matrices publiées ont été imputées sur les cohortes entières. Aucun nouveau jeu externe ; le groupe allemand de validation participe ici au pool et aux plis. Les résultats ne prouvent pas une valeur causale ou une association indépendante de chaque protéine.\n\n'
text+='## Vérifications\n\n'+json.dumps(ver,ensure_ascii=False,indent=2)+'\n\n'
text+='Le Cox clinique historique a été reproduit sur les 15 plis : alpha, risques, probabilités à 12/24 mois et quatre métriques. Les six lignes de référence reproduisent exactement les valeurs fournies à trois décimales. Toutes les nouvelles métriques ont été recalculées à partir des prédictions hors apprentissage.\n\n'
text+='## Panel\n\n'+', '.join(json.loads((OUT/'manifest.json').read_text())['genes'])+'. FAM49B = CYRIB.\n\n'
text+='## Reproductibilité\n\nrun_cox29.py et PROTOCOLE.md décrivent le calcul. manifest.json contient les empreintes des sources et les versions. Les fichiers de prédictions, réglages, métriques par pli, coefficients pénalisés et modèles par pli sont conservés. Aucun modèle final sur les 252 patients destiné au déploiement.\n'
(OUT/'SYNTHESE.md').write_text(text,encoding='utf-8')
print('Verification:',ver)
print('Alpha choices:',choices.groupby(['model','alpha']).size().to_string())
print('Primary repeat scores:',reps[reps.model.eq('panel29_clinical3')].to_string(index=False))
print('Saved comparison image and synthesis')
