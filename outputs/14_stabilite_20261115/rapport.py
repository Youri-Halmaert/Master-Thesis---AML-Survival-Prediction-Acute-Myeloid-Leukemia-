from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=Path(__file__).parent
def read(name):return pd.read_csv(out/(name+'.csv'))
labels=['BeatAML','CPTAC','CPTAC_alternatif','Allemagne','Chine']
def table(df):
    def fmt(x):return f'{x:.3f}'.replace('.',',') if isinstance(x,(float,np.floating)) else str(x)
    return '\n'.join(['| '+' | '.join(df.columns)+' |','|'+'|'.join(['---']*len(df.columns))+'|']+['| '+' | '.join(fmt(x) for x in r)+' |' for r in df.itertuples(index=False,name=None)])
r=read('repetitions')
assert len(r)==150 and r.uno36.notna().all() and len(read('erreurs'))==0
s=r[r.modele!='Clinique'].groupby(['cohorte','modele']).agg(delta_Uno=('delta_uno36','mean'),min_Uno=('delta_uno36','min'),max_Uno=('delta_uno36','max'),gains_sur_10=('delta_uno36',lambda x:int((x>0).sum())),delta_Brier24=('delta_brier24','mean')).reset_index()
s.to_csv(out/'stabilite_resume.csv',index=False)
fig,ax=plt.subplots(figsize=(9,5))
for j,(name,colour) in enumerate([('BCL2_CD47','#126783'),('Selection','#b44e2b')]):
    for i,label in enumerate(labels):
        v=r[(r.cohorte==label)&(r.modele==name)].delta_uno36
        pos=i+(j-.5)*.28
        ax.scatter(v,np.full(len(v),pos),s=16,alpha=.55,color=colour,label=name if i==0 else None)
        ax.plot(v.mean(),pos,'D',ms=6,color=colour)
ax.set_yticks(range(len(labels)),[x.replace('_alternatif',' (durée alternative)') for x in labels])
ax.axvline(0,color='black',lw=.8)
ax.set_xlabel('Écart de C-index Uno à 36 mois par rapport à la clinique seule')
ax.set_title('Dix partitions des mêmes patients · losanges = moyennes')
ax.invert_yaxis()
ax.legend()
fig.tight_layout()
fig.savefig(out/'stabilite.png',dpi=160)
base=read('base_moyennes')
pivot=base[base.modele.eq('Clinique_PCA5')].pivot(index=['cible','cohorte'],columns='base',values='brier24').reset_index()
rec=read('clinique_regroupee_recalculee')
assert len(rec)==20 and rec.groupby('cohorte').pli.nunique().eq(5).all()
new=rec.groupby('cohorte').uno36.mean().rename('Clinique').to_frame()
root=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche\outputs')
ref=pd.read_csv(root/'12_commun_4_cohortes_20261112/results/regroupe/metrics.csv')
new['PCA combiné (étape 12)']=ref[ref.model.eq('pca_combined')].groupby('cohort').uno36.mean()
f=read('frequences')
g=read('sous_groupes')
sg=g[g.cohorte.isin(['BeatAML','CPTAC','CPTAC_alternatif'])&g.variable.eq('eln')&g.groupe.isin(['Favorable','Intermediate','Adverse'])].groupby(['cohorte','groupe','modele']).harrell.mean().unstack().reset_index()
report=['# Stabilité de la sélection et survie dans les quatre cohortes',
'## 1. Répéter les partitions',
'Chaque patient est évalué une fois par répétition dans un pli de test. La première répétition reproduit les quatre métriques de chacun des 75 résultats de l’étape 13. Les neuf suivantes utilisent de nouvelles partitions stratifiées par plateforme et décès. Les deux définitions CPTAC utilisent les mêmes patients et partitions. Les deux protéines du panel exploratoire sont choisies à nouveau à chaque entraînement parmi les gènes admissibles. La pénalité ridge reste fixée à 10.',
table(s),'Un delta Uno positif indique un meilleur classement. Un delta Brier négatif indique une erreur de prédiction plus faible. Min et max mesurent la sensibilité à la partition sur les mêmes patients. Les dix résultats se recouvrent et leur étendue ne constitue pas un intervalle de confiance.',
'![Écarts entre modèles](stabilite.png)',
'## 2. Examiner les protéines sélectionnées',
table(f.groupby('cohorte',sort=False).head(3)),
'La fréquence compte les entraînements (50 par définition et par cohorte). Les patients se retrouvent dans plusieurs entraînements. Une protéine fréquente reste un candidat exploratoire.',
'## 3. Examiner les résultats dans chaque groupe ELN',
'Moyenne sur les dix répétitions du C-index de Harrell par groupe. Seules des paires de patients d’un même pli contribuent au score d’une répétition. Le tableau détaillé inclut aussi le sexe, l’âge, les effectifs, décès et paires pour chaque répétition.',table(sg),
'## 4. Recalculer le Cox clinique regroupé',
'Le calcul reprend les patients, transformations et pénalités choisis sur les plis internes archivés de l’étape 12. Un solveur du Cox ridge utilise la vraisemblance partielle de Breslow. Les scores individuels et les probabilités de survie à 12 et 24 mois reproduisent les quatre plis initialement disponibles, à 0,0003 et 0,0001 près respectivement. Le pli 3 peut ainsi être évalué sans consulter ses issues pour choisir un paramètre. Comparaison sur les cinq plis, en C-index Uno à 36 mois.',
table(new.reset_index()),
'## 5. Comparer les risques de base',
'Deux Cox utilisent les mêmes plis externes, coefficients communs aux études, variables et pénalité ridge fixée à 10. La variante stratifiée forme les ensembles à risque au sein de chaque étude et estime quatre risques de base. Les coefficients sont donc aussi réestimés. Les modèles combinés utilisent cinq composantes protéomiques apprises sur l’entraînement. Les probabilités sont évaluées sur des patients des quatre études connues. Les scores et probabilités de la variante à risque de base commun ont été contrôlés avec une seconde implémentation. Le tableau présente le Brier à 24 mois (plus faible est meilleur).',
table(pivot),
'Le changement de définition CPTAC peut aussi modifier les coefficients communs et donc les prédictions dans les autres études. Les risques de base propres à chaque étude requièrent des données de survie dans cette étude pendant l’entraînement. Le transfert vers une cinquième étude demeure une question distincte.',
'Les fichiers CSV conservent les résultats par pli. Pour reproduire cette étape avec l’environnement Python du projet, exécuter stabilite.py, risque_base.py, diagnostic_ph.py et transfert.py, puis rapport.py.']
ph=read('diagnostic_PH')
report.extend(['## 6. Vérifier les risques proportionnels',
'Diagnostic exploratoire avec un Cox sans pénalité ajusté sur chaque cohorte entière, limité aux patients avec âge, sexe, ELN classé et deux protéines observées. L’âge est exprimé par décennie et les protéines par écart-type de plateforme. Les deux plateformes allemandes ont chacune leur risque de base. Les tests utilisent les résidus de Schoenfeld et le rang du temps. La correction de Benjamini-Hochberg porte sur les 30 tests, y compris la sensibilité CPTAC.',
table(ph[ph.q_BH<.05][['cohorte','variable','n','deces','p','q_BH']]),
'En Chine, le contraste ELN adverse versus favorable présente un signal de variation dans le temps. Un rapport de risques unique pour ce contraste mérite donc une interprétation prudente. Dans les deux nouvelles cohortes, aucun test ne franchit le seuil ajusté de 0,05. La puissance dépend des effectifs. Les estimations et intervalles du modèle descriptif sont dans diagnostic_PH.csv.',
'[Méthode des résidus de Schoenfeld, documentation lifelines](https://lifelines.readthedocs.io/en/latest/jupyter_notebooks/Proportional%20hazard%20assumption.html)'])
report.extend(['### Contraste ELN en Chine avant et après un an',
'Après observation du signal, deux ajustements descriptifs utilisent les mêmes variables. Le premier censure administrativement à 12 mois. Le second commence à 12 mois chez les patients encore suivis et vivants. Les intervalles de confiance sont ceux de chaque ajustement. Cette exploration ne teste pas directement la différence entre les deux périodes.',
table(read('chine_eln_periodes'))])
transfer=read('transfert')
differences=read('transfert_ecarts')
report.extend(['## 7. Transférer un petit panel vers une quatrième cohorte',
'Chaque rotation entraîne le Cox ridge stratifié sur trois études. Le panel exploratoire retient les deux gènes ayant les plus grands scores absolus après moyenne des associations avec les résidus cliniques des trois études, pondérées à parts égales. Les protéines de la quatrième étude sont standardisées ensemble sans utiliser ses issues. Cette adaptation transductive suppose que plusieurs protéomes de la plateforme cible sont disponibles. Le test utilise les mêmes 912 patients déjà étudiés au cours du projet et demeure exploratoire.',
table(transfer[transfer.cible.eq('principal')].pivot(index='etude',columns='modele',values='harrell').reset_index()),
'Écarts de C-index Harrell contre le modèle clinique. Intervalles conditionnels aux modèles et à la normalisation déjà ajustés, par 1 000 rééchantillonnages appariés des patients de test. Les résultats par sous-groupe et par définition de survie sont archivés.',
table(differences[differences.cible.eq('principal')][['etude','modele','delta','IC95_bas','IC95_haut']]),
'Le panel appris pour tester CPTAC contient FERMT3 et PYGB. Son score est de 0,612 contre 0,595 pour la clinique seule. Dans BeatAML, le panel appris sur les trois autres cohortes (PYCR1 et RCC1) obtient 0,680 contre 0,733. Les rotations ne dégagent pas de paire universelle.'])
report.insert(1,'Dans BeatAML et CPTAC, la sélection de deux protéines au sein de chaque entraînement obtient un C-index Uno inférieur à celui de la clinique dans chacune des dix répétitions avec la durée principale. Pour le modèle regroupé clinique + cinq composantes protéomiques, un risque de base propre à chaque étude réduit le Brier à 24 mois de 0,181 à 0,172 dans BeatAML et de 0,229 à 0,192 dans CPTAC. Les deux expériences évaluent des modèles différents.')
(out/'SYNTHESE.md').write_text('\n\n'.join(report),encoding='utf-8')
