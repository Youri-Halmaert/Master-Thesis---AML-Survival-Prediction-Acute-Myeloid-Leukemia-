from pathlib import Path
import sys,json,html
import numpy as np,pandas as pd,joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from threadpoolctl import threadpool_limits
from run_common import HERE,OUT,BASE,CommonPreprocessor,export
sys.path.insert(0,str(BASE))
from report import conditional_ci,mdtable,LABELS
FIG=OUT/'figures';FIG.mkdir(exist_ok=True)
COHORTS=['Allemagne','Chine','BeatAML','CPTAC']
MODES=['separe_'+c for c in COHORTS]+['regroupe']+['transfert_'+c for c in COHORTS]
def read(p):return pd.read_csv(p,keep_default_na=False,na_values=[''])
def main():
 summaries=[];groups=[]
 for mode in MODES:
  export(mode);met=read(OUT/mode/'metrics.csv');pred=read(OUT/mode/'predictions.csv')
  for (cohort,model),m in met.groupby(['cohort','model']):
   row={'experience':mode,'cohort':cohort,'model':model,'folds':m.fold.nunique(),'patients':int(m.n.sum()),'events':int(m.events.sum())}
   for metric in ['harrell','uno36','brier12','brier24']:
    expected=1 if mode.startswith('transfert') else 5
    row[metric]=float(m[metric].mean()) if m[metric].notna().sum()==expected else np.nan
    row[metric+'_folds']=int(m[metric].notna().sum())
   summaries.append(row)
  for (cohort,model),pp in pred.groupby(['cohort','model']):
   expected=1 if mode.startswith('transfert') else 5
   if pp.fold.nunique()!=expected:continue
   subsets=[('Tous','Tous',pp)]+[(var,str(g),s) for var in ['eln','sex','age_group'] for g,s in pp.groupby(var)]
   for var,g,s in subsets:
    score,lo,hi,pairs,folds,boots=conditional_ci(s)
    groups.append({'experience':mode,'cohort':cohort,'model':model,'variable':var,'groupe':g,'n':len(s),'deces':int(s.event.sum()),'harrell_intra_plis':score,'IC95_bas_conditionnel':lo,'IC95_haut_conditionnel':hi,'paires_comparables':pairs,'plis_estimables':folds,'petit_effectif':len(s)<20 or s.event.sum()<5})
  print(mode,'summary complete',flush=True)
 s=pd.DataFrame(summaries);g=pd.DataFrame(groups)
 s.to_csv(OUT/'comparaison_experiences.csv',index=False,encoding='utf-8-sig');g.to_csv(OUT/'resultats_par_sous_groupe.csv',index=False,encoding='utf-8-sig')
 wide=s[s.model.isin(['clinical','pca_combined'])].copy()
 wide['strategie']=wide.experience.map(lambda x:'Regroupé' if x=='regroupe' else ('Transfert adapté' if x.startswith('transfert') else 'Séparé'))
 table=wide.pivot(index=['cohort','model'],columns='strategie',values='harrell').reset_index();table.to_csv(OUT/'comparaison_harrell.csv',index=False,encoding='utf-8-sig')
 fig,axes=plt.subplots(2,2,figsize=(13,8));models=['clinical','pca_proteomic','pca_combined'];colors=['#466b94','#33947e','#d38a39']
 for ax,cohort in zip(axes.ravel(),COHORTS):
  for k,(mode,label) in enumerate([('separe_'+cohort,'Séparé'),('regroupe','Regroupé'),('transfert_'+cohort,'Transfert adapté')]):
   x=s[s.cohort.eq(cohort)&s.experience.eq(mode)].set_index('model').reindex(models)
   ax.bar(np.arange(3)+(k-1)*.25,x.harrell,width=.24,color=colors[k],label=label)
  ax.axhline(.5,color='#999',linestyle='--');ax.set(xticks=np.arange(3),xticklabels=['Clinique','PCA protéines','PCA combiné'],ylim=(0,1),ylabel='C-index Harrell',title=cohort+(' — cible provisoire' if cohort=='CPTAC' else ''));ax.legend(fontsize=8)
 fig.suptitle('Panel commun : comparaison descriptive des stratégies\nTransfert : normalisation des protéomes cibles sans leurs issues\nClinique regroupé : absent car échec numérique dans un pli sur cinq',fontsize=12);fig.tight_layout();fig.savefig(FIG/'comparaison_strategies.png',dpi=150);plt.close(fig)
 counts=read(OUT/'effectifs_panel_commun.csv')
 lines=['# Protéines communes et analyse des quatre ensembles','12 novembre 2026. Cette étape complète l’analyse prioritaire BeatAML/CPTAC. Le choix de durée CPTAC reste provisoire et affecte toutes les analyses qui l’incluent.',
 '## Panel commun','**3 597 symboles de gènes communs**, sans correction automatique d’alias et avec exclusions des annotations ambiguës. Le panel allemand exige la présence dans découverte ET validation, avec la correspondance UniProt déjà documentée dans le projet. On compare donc des mesures associées aux mêmes gènes ; l’identité exacte des isoformes/peptides n’est pas garantie.',mdtable(counts,3),
 'Total : **912 patients, 403 décès**. Les identifiants portent un préfixe de cohorte. La liste complète et les identifiants d’origine sont dans results/proteines_communes_correspondances.csv.',
 '## Échelles de mesure','Les valeurs fournies sont sur des échelles différentes. La figure suivante est descriptive et utilise les données complètes ; elle ne sert pas aux prédictions évaluées. Le z-score réduit les différences de moyenne/dispersion, sans démontrer la disparition de tous les effets techniques.',
 '![Échelles de mesure](results/figures/echelles_avant_apres.png)',
 '## Trois expériences','1. Modèles séparés dans chaque étude, même panel de départ.\n2. Modèle regroupé, entraîné avec des patients des quatre études et évalué sur de nouveaux patients des mêmes études.\n3. Entraînement sur trois études et évaluation sur la quatrième. Pour rendre les mesures comparables, la normalisation de la plateforme cible utilise ses protéomes **sans leurs issues** : adaptation transductive déclarée, différente d’un déploiement sur un patient isolé.',
 'Modèles : référence Kaplan–Meier, Cox clinique ridge, PCA + Cox protéines, PCA + Cox combiné. Les modèles restent exploratoires ; cette phase ne répète pas toutes les variantes ni les deux protéines cibles.',
 '## Comparaison des stratégies',
 'Le Cox clinique regroupé a échoué au pli externe 3 (débordement numérique). Ses moyennes globales et ses analyses de sous-groupes sont donc exclues : elles ne reposeraient que sur 4 plis sur 5. Les prédictions disponibles et les erreurs restent archivées. Aucun remplacement de paramètre après consultation des résultats de test.',
 'C-index Harrell : moyenne des cinq plis pour les validations internes séparées/regroupées ; score du jeu cible complet pour le transfert. Les partitions des expériences séparées et regroupées diffèrent. Les écarts sont descriptifs, pas des tests appariés ni des preuves de supériorité.',mdtable(table),
 '![Comparaison des stratégies](results/figures/comparaison_strategies.png)',
 '## Résultats du modèle regroupé, par étude',mdtable(s[s.experience.eq('regroupe')][['cohort','model','patients','events','harrell','uno36','brier12','brier24']]),
 'Les pondérations de censure pour Uno/Brier sont apprises sur les patients d’entraînement de la même étude. Les métriques de calibration et IPCW ne sont pas présentées pour le transfert, car transporter la distribution de censure et le risque de base vers une nouvelle étude demanderait des hypothèses supplémentaires.',
 '## Groupes ELN dans le modèle regroupé',
 'Le modèle global est évalué séparément par ELN dans chaque étude. Les comparaisons entre patients de différents plis sont exclues. Les intervalles bootstrap sont conditionnels aux modèles entraînés et ne mesurent pas toute l’incertitude du réentraînement. Tous les modèles et sous-groupes (ELN, sexe, âge) sont exportés dans results/resultats_par_sous_groupe.csv.']
 for cohort in COHORTS:
  sub=g[g.experience.eq('regroupe')&g.cohort.eq(cohort)&g.model.eq('pca_combined')&g.variable.eq('eln')]
  lines.extend(['### '+cohort,mdtable(sub[['groupe','n','deces','harrell_intra_plis','IC95_bas_conditionnel','IC95_haut_conditionnel','petit_effectif']])])
 lines.extend(['## Limites à conserver dans la présentation',
 '- Cible CPTAC non validée ; aucun gain impliquant cette étude ne résout l’ambiguïté des temps.\n- ELN natifs de versions différentes : libellés conservés, sans reclassification commune.\n- Cohortes hétérogènes (âge, diagnostic, traitements, plateformes, prétraitements publiés). Les coefficients et le risque de base communs du Cox sont une hypothèse forte.\n- Normalisation apprise dans chaque entraînement pour les études connues ; normalisation sur protéomes cibles sans issues uniquement dans le transfert déclaré.\n- Une répétition de validation imbriquée et absence de test prospectif. Les intervalles conditionnels ne remplacent pas une étude de stabilité.\n- L’intersection concerne les symboles de gènes : les noms anciens et les groupes ambigus sont volontairement exclus. La sélection biologique personnelle et les deux protéines cibles restent à traiter ultérieurement.',
 '## Fichiers et reproduction',
 'PROTOCOLE_COMMUN.md fixe les règles avant les scores. results/manifest.json et results/sources.json gardent les empreintes des sources et du code au lieu du calcul. Les checkpoints contiennent les partitions, transformations, modèles, paramètres et adaptations transductives. Les résultats individuels restent locaux.',
 'Les chemins d’origine dans le manifeste documentent le lieu exact du calcul. Après déplacement du dossier, utiliser reproduce_fresh.py pour lancer une nouvelle reproduction dans results_reproduction, sans modifier les résultats archivés.'])
 (HERE/'SYNTHESE_COMMUNE.md').write_text('\n\n'.join(lines),encoding='utf-8')
 print('Common report complete',flush=True)
if __name__=='__main__':
 with threadpool_limits(limits=2):main()
