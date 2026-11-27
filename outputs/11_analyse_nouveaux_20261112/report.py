"""Descriptive figures and conditional, within-fold evaluation of saved predictions."""
from pathlib import Path
import json,html
import numpy as np
import pandas as pd
import joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sksurv.metrics import concordance_index_censored
from model import Preprocessor,export,SEED  # resolves historical __main__.Preprocessor pickles
HERE=Path(__file__).parent;OUT=HERE/'results';FIG=OUT/'figures';FIG.mkdir(exist_ok=True)
LABELS={'null':'Kaplan–Meier','clinical':'Cox clinique','linear_proteomic':'Cox elastic net protéines','linear_combined':'Cox elastic net combiné','pca_proteomic':'PCA + Cox protéines','pca_combined':'PCA + Cox combiné','forest_proteomic':'Forêt de survie protéines','forest_combined':'Forêt de survie combinée'}
COLORS={'Favorable':'#21846b','Intermediate':'#cc941f','Adverse':'#b64a59','Missing':'#777777','FavorableOrIntermediate':'#9e90bb','IntermediateOrAdverse':'#8461a4'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
def mdtable(d,decimals=3):
 d=d.copy()
 for col in d:
  if pd.api.types.is_float_dtype(d[col]):d[col]=d[col].map(lambda x:'n.e.' if pd.isna(x) else f'{x:.{decimals}f}')
 return '| '+' | '.join(map(str,d.columns))+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(str(v).replace('|',' / ') for v in row)+' |' for row in d.fillna('n.e.').to_numpy())
def pair_counts(d):
 numer=0.;denom=0;folds=0
 for _,s in d.groupby('fold'):
  if len(s)<2 or not s.event.any():continue
  try:
   _,co,di,ties,_=concordance_index_censored(s.event.astype(bool).to_numpy(),s.time.to_numpy(),s.risk.to_numpy())
  except ValueError:continue
  n=int(co+di+ties)
  if n:numer+=co+.5*ties;denom+=n;folds+=1
 return numer,denom,folds
def pair_matrices(s):
 t=s.time.to_numpy();e=s.event.to_numpy(dtype=bool);r=s.risk.to_numpy()
 earlier=(t[:,None]<t[None,:])|((t[:,None]==t[None,:])&~e[None,:])
 directed=earlier&e[:,None]
 comparable=np.triu(directed|directed.T,1).astype(float)
 diff=r[:,None]-r[None,:]
 tied=abs(diff)<=1e-8
 concordant=((directed&(diff>1e-8))|(directed.T&(diff< -1e-8))).astype(float)
 numerator=np.triu((concordant+.5*tied)*comparable,1)
 return numerator,comparable
def conditional_ci(d,repeats=300):
 n,den,f=pair_counts(d)
 if den==0:return np.nan,np.nan,np.nan,0,0,0
 rng=np.random.default_rng(SEED);vals=[];groups=[s for _,s in d.groupby('fold')]
 matrices=[pair_matrices(s) for s in groups]
 assert np.isclose(sum(x.sum() for x,y in matrices),n)
 assert sum(y.sum() for x,y in matrices)==den
 for _ in range(repeats):
  v=0.;dd=0.
  for s,(numerator,comparable) in zip(groups,matrices):
   weights=np.bincount(rng.integers(0,len(s),len(s)),minlength=len(s))
   v+=float(weights@numerator@weights);dd+=float(weights@comparable@weights)
  if dd:vals.append(v/dd)
 lo,hi=np.quantile(vals,[.025,.975]) if len(vals)>=100 else (np.nan,np.nan)
 return n/den,lo,hi,den,f,len(vals)
def descriptive(name,p,c):
 rows=[]
 for variable in ['eln','sex','age_group']:
  for group,cc in c.groupby(variable,dropna=False):
   km=KaplanMeierFitter().fit(cc.time,cc.event)
   follow=KaplanMeierFitter().fit(cc.time,~cc.event)
   rows.append({'cohorte':name,'variable':variable,'groupe':group,'n':len(cc),'deces':int(cc.event.sum()),'censures':int((~cc.event).sum()),'survie_mediane_mois':float(km.median_survival_time_),'suivi_median_inverse_KM_mois':float(follow.median_survival_time_),'survie12_KM':float(km.predict(12)) if cc.time.max()>=12 else np.nan,'survie24_KM':float(km.predict(24)) if cc.time.max()>=24 else np.nan})
 fig,axes=plt.subplots(1,3,figsize=(15,4.5))
 for ax,var,title in zip(axes,['eln','sex','age_group'],['Groupes ELN','Sexe','Âge']):
  for group,cc in c.groupby(var):
   # Too-small/ambiguous groups stay in tables, not as misleading KM curves.
   if len(cc)<5:continue
   km=KaplanMeierFitter().fit(cc.time,cc.event,label=f'{group} (n={len(cc)}, décès={cc.event.sum()})')
   km.plot_survival_function(ax=ax,ci_show=False,color=COLORS.get(group),show_censors=True)
  ax.set(title=title,xlabel='Mois',ylabel='Survie estimée',ylim=(0,1.03),xlim=(0,min(60,c.time.max())));ax.legend(fontsize=7)
 fig.suptitle(name+(' — durée provisoire, interprétation limitée' if name=='CPTAC' else ' — AML au diagnostic initial'),fontsize=13)
 fig.tight_layout();fig.savefig(FIG/(name+'_survie.png'));plt.close(fig)
 eligible=p.columns[p.notna().mean().ge(.8)];x=p[eligible].fillna(p[eligible].median());x=x.loc[:,x.std(ddof=0).gt(1e-12)]
 pca=PCA(n_components=2,svd_solver='randomized',random_state=SEED);z=pca.fit_transform(StandardScaler().fit_transform(x))
 fig,axes=plt.subplots(1,2,figsize=(11,4.5))
 for group,idx in c.groupby('eln').groups.items():
  pos=c.index.get_indexer(idx);axes[0].scatter(z[pos,0],z[pos,1],label=f'{group} (n={len(pos)})',s=24,alpha=.8,color=COLORS.get(group))
 axes[0].legend(fontsize=7);axes[0].set(xlabel=f'PC1 ({pca.explained_variance_ratio_[0]:.1%})',ylabel=f'PC2 ({pca.explained_variance_ratio_[1]:.1%})',title='PCA descriptive par ELN')
 if name=='CPTAC':
  for group,idx in c.groupby('specimen_type').groups.items():
   pos=c.index.get_indexer(idx);axes[1].scatter(z[pos,0],z[pos,1],label=f'{group} (n={len(pos)})',s=24,alpha=.8)
  axes[1].legend(fontsize=8);axes[1].set(xlabel='PC1',ylabel='PC2',title='Source du prélèvement')
 else:
  axes[1].hist(p.isna().mean(axis=0)*100,bins=25,color='#476b93');axes[1].axvline(20,color='#b64a59',linestyle='--');axes[1].set(xlabel='% manquant par protéine',ylabel='Nombre de protéines',title='Disponibilité des protéines')
 fig.suptitle(name+' — exploration uniquement, hors évaluation prédictive',fontsize=12);fig.tight_layout();fig.savefig(FIG/(name+'_qualite_pca.png'));plt.close(fig)
 pd.DataFrame({'ID':c.index,'PC1':z[:,0],'PC2':z[:,1],'eln':c.eln.to_numpy()}).to_csv(OUT/(name+'_pca_descriptive.csv'),index=False)
 return rows
def summarize(name):
 export(name);folder=OUT/name;pred=pd.read_csv(folder/'predictions.csv',keep_default_na=False,na_values=['']);met=pd.read_csv(folder/'metrics.csv',keep_default_na=False,na_values=[''])
 summary=met.groupby('model').agg(plis=('fold','nunique'),n_predictions=('n','sum'),harrell=('harrell','mean'),uno36=('uno36','mean'),brier12=('brier12','mean'),brier24=('brier24','mean')).reset_index()
 for metric in ['harrell','uno36','brier12','brier24']:
  coverage=met.groupby('model')[metric].count();summary['plis_'+metric]=summary.model.map(coverage)
  summary.loc[summary['plis_'+metric]<5,metric]=np.nan
 summary.to_csv(folder/'resume_modeles.csv',index=False,encoding='utf-8-sig')
 groups=[]
 for model,pp in pred.groupby('model'):
  items=[('Tous','Tous',pp)]
  items.extend((var,str(group),s) for var in ['eln','sex','age_group'] for group,s in pp.groupby(var))
  for var,group,s in items:
   score,lo,hi,pairs,nfold,nboot=conditional_ci(s)
   groups.append({'cohorte':name,'model':model,'variable':var,'groupe':group,'n':len(s),'deces':int(s.event.sum()),'cindex_intra_plis':score,'IC95_bas_conditionnel':lo,'IC95_haut_conditionnel':hi,'paires_comparables':pairs,'plis_estimables':nfold,'bootstrap_valides':nboot,'petit_effectif':len(s)<20 or s.event.sum()<5})
 sg=pd.DataFrame(groups);sg.to_csv(folder/'resultats_sous_groupes.csv',index=False,encoding='utf-8-sig')
 fig,ax=plt.subplots(figsize=(10,5));plot=summary.sort_values('uno36')
 ax.barh([LABELS[m] for m in plot.model],plot.uno36,color='#466b94');ax.axvline(.5,color='#999999',linestyle='--');ax.set(xlim=(0,1),xlabel='C-index Uno à 36 mois — moyenne des 5 plis',title=name+(' — cible provisoire' if name.startswith('CPTAC') else ' — prédictions hors entraînement'))
 fig.tight_layout();fig.savefig(FIG/(name+'_modeles.png'));plt.close(fig)
 calibration=[]
 fig,axes=plt.subplots(1,2,figsize=(10,4.5))
 for ax,horizon in zip(axes,[12,24]):
  ax.plot([0,1],[0,1],color='#999999',linestyle='--')
  for model in ['clinical','pca_combined']:
   s=pred[pred.model.eq(model)].copy()
   s['bin']=pd.qcut(s[f'survival{horizon}'],3,labels=False,duplicates='drop')
   xs=[];ys=[]
   for bin_,cc in s.groupby('bin'):
    km=KaplanMeierFitter().fit(cc.time,cc.event)
    observed=float(km.predict(horizon)) if cc.time.max()>=horizon else np.nan
    mean=float(cc[f'survival{horizon}'].mean());xs.append(mean);ys.append(observed)
    calibration.append({'model':model,'horizon':horizon,'tertile':int(bin_)+1,'n':len(cc),'n_at_risk':int(cc.time.ge(horizon).sum()),'mean_predicted_survival':mean,'KM_observed_survival':observed})
   ax.plot(xs,ys,'o-',label=LABELS[model])
  ax.set(title=f'{horizon} mois',xlabel='Probabilité de survie prédite moyenne',ylabel='Survie Kaplan–Meier observée',xlim=(0,1),ylim=(0,1));ax.legend(fontsize=8)
 fig.suptitle(name+' — calibration descriptive hors entraînement par tertiles',fontsize=12);fig.tight_layout();fig.savefig(FIG/(name+'_calibration.png'));plt.close(fig)
 pd.DataFrame(calibration).to_csv(folder/'calibration_descriptive.csv',index=False,encoding='utf-8-sig')
 return summary,sg
def main():
 data=joblib.load(OUT/'prepared.joblib');desc=[]
 for name,(p,c) in data.items():desc.extend(descriptive(name,p,c))
 pd.DataFrame(desc).to_csv(OUT/'description_sous_groupes.csv',index=False,encoding='utf-8-sig')
 if not all(len(list((OUT/n).glob('fold_*.joblib')))==5 for n in ['BeatAML','CPTAC','CPTAC_sensitivity']):
  print('Descriptions terminées ; modèles encore en cours.');return
 summaries={};groups={}
 for n in ['BeatAML','CPTAC','CPTAC_sensitivity']:summaries[n],groups[n]=summarize(n)
 # Paired sensitivity on identical held-out subjects; no selection of outcome definition.
 a=summaries['CPTAC'];b=summaries['CPTAC_sensitivity'];compare=a.merge(b,on='model',suffixes=('_principal','_alternatif'))
 compare.to_csv(OUT/'sensibilite_codage_cptac.csv',index=False,encoding='utf-8-sig')
 report=['# Analyses prioritaires : BeatAML et CPTAC','Calculs du 12 novembre 2026. Données sources et analyses antérieures conservées.','## Ce qui a été réalisé',
 'Deux analyses indépendantes, huit modèles par cohorte (référence Kaplan–Meier, Cox clinique, Cox elastic net protéines/combiné, PCA + Cox protéines/combiné, forêts de survie protéines/combinée). Validation imbriquée 5 × 3. Les deux protéines cibles et la sélection personnelle restent pour une phase ultérieure. Voir LECTURE_RESULTATS.md pour l’interprétation des résultats globaux, ELN, sexe et âge.',
 '## Populations retenues',
 '| Cohorte | Patients | Décès | Protéines fournies |\n|---|---:|---:|---:|\n'+ '\n'.join(f'| {n} | {len(c)} | {int(c.event.sum())} | {p.shape[1]} |' for n,(p,c) in data.items()),
 'BeatAML : AML au diagnostic initial, durée positive. Neuf pertes de suivi sont censurées au dernier suivi conformément au dictionnaire, avec un indicateur conservé. Deux ELN ambigus et un âge manquant sont gérés sans exclusion dépendante du résultat. La population diffère des 192 protéomes bruts.',
 'CPTAC : un échantillon par cas, priorité moelle, exclusion des doublons et des correspondances ambiguës. Les 159 patients incluent 104 décès. Les 217 colonnes de patients du TSV ne sont pas 217 patients indépendants. La table de correspondance et les motifs sont exportés.',
 '## Limite déterminante : survie CPTAC',
 'Avec l’autorisation de l’utilisateur, la cible principale provisoire est « Days to last contact or death » + Status. Deux durées nulles sont exclues. Le point de départ reste non confirmé. Parmi les 159 patients analysés, 58 décès ont une durée différente dans Death. Les scores CPTAC ci-dessous sont donc conditionnels à cette construction, et ne doivent pas être présentés comme validation d’un pronostic clinique.',
 'La sensibilité conserve les mêmes patients et plis, utilise Death chez les décédés et la durée principale chez les vivants, puis réentraîne Cox clinique et PCA + Cox combiné. Cette combinaison peut elle-même mélanger des origines temporelles : elle teste l’instabilité du codage, sans valider une définition.',
 '## Performances globales',
 'Moyennes des cinq plis externes. C-index : plus élevé = meilleur ordre des risques ; Brier : plus faible = meilleure précision des probabilités. n.e. signifie non estimable sur les cinq plis, jamais zéro. Les scores servent à comparer les modèles dans une même cohorte ; les différences entre cohortes ne mesurent pas un effet de pays.']
 for n in ['BeatAML','CPTAC']:
  table=summaries[n][['model','plis','harrell','uno36','brier12','brier24']].copy();table.model=table.model.map(LABELS)
  report.extend(['### '+n,mdtable(table),f'![Modèles {n}](results/figures/{n}_modeles.png)',f'![Calibration {n}](results/figures/{n}_calibration.png)'])
 report.extend(['## Résultats séparés par ELN',
 'Le même modèle global est évalué au sein de chaque groupe. Les C-index sont calculés uniquement sur les paires de patients appartenant au même pli : aucun mélange de scores bruts provenant de modèles différents. Les tableaux ci-dessous montrent Cox clinique et PCA + Cox combiné comme comparateurs fixés, pas comme gagnants sélectionnés après examen des résultats. Tous les modèles, sexes et classes d’âge figurent dans resultats_sous_groupes.csv.'])
 for n in ['BeatAML','CPTAC']:
  g=groups[n];table=g[g.variable.eq('eln')&g.model.isin(['clinical','pca_combined'])][['model','groupe','n','deces','cindex_intra_plis','IC95_bas_conditionnel','IC95_haut_conditionnel','petit_effectif']].copy();table.model=table.model.map(LABELS)
  report.extend(['### '+n,mdtable(table),f'![Survie {n}](results/figures/{n}_survie.png)',f'![Qualité {n}](results/figures/{n}_qualite_pca.png)'])
 report.append('## Performances par sexe et âge')
 for n in ['BeatAML','CPTAC']:
  g=groups[n];table=g[g.variable.isin(['sex','age_group'])&g.model.isin(['clinical','pca_combined'])][['model','variable','groupe','n','deces','cindex_intra_plis','IC95_bas_conditionnel','IC95_haut_conditionnel','petit_effectif']].copy();table.model=table.model.map(LABELS)
  report.extend(['### '+n,mdtable(table)])
 report.extend(['Les intervalles sont des bootstrap conditionnels (300 rééchantillonnages à l’intérieur des plis), modèles figés. Ils ne couvrent pas l’incertitude du réentraînement. Les groupes <20 patients ou <5 décès sont signalés ; les classes ELN ambiguës d’un seul patient ne permettent pas d’estimer une performance.',
 '## Sensibilité à la durée CPTAC',mdtable(compare[['model','uno36_principal','uno36_alternatif','brier12_principal','brier12_alternatif','brier24_principal','brier24_alternatif']]),
 '## Contrôles et limites',
 '- Imputation médiane, filtre de disponibilité à 80 %, retrait des constantes, z-scores et PCA appris dans chaque entraînement. Les paramètres des modèles sont choisis sur les trois plis internes uniquement.\n- Prédictions hors entraînement pour chaque patient ; partitions et modèles sauvegardés. Aucun réentraînement global n’est présenté comme une évaluation.\n- Les versions ELN diffèrent : BeatAML 2017 ; CPTAC rattaché à la référence 2022 de l’article, sans harmonisation artificielle.\n- Données déjà prétraitées par les auteurs ; leur correction de lot globale n’est pas rejouable dans les plis. Version de correction du TSV CPTAC encore non confirmée.\n- Une seule répétition de validation croisée : résultats exploratoires et sensibles au découpage. Les grilles, indicatrices de données manquantes et pénalisation clinique sont documentées ; ce n’est pas une reproduction identique des 26 variantes chinoises.\n- Les Kaplan–Meier et la PCA descriptive utilisent toute la cohorte et ne servent ni à choisir ni à évaluer les modèles. Pas de preuve de valeur clinique ajoutée sur la seule comparaison de scores.',
 'Une fiche EXPLIQUER_COX.md fournit une explication de la vraisemblance partielle avec un exemple à trois patients. Les figures de calibration sont descriptives, par tertiles de probabilités hors entraînement ; les effectifs encore à risque sont exportés et les courbes ne sont pas une validation externe.',
 '## Prochaine étape',
 'Confirmer les définitions de survie CPTAC avec la source/tuteur ; ensuite approfondir la stabilité des modèles et préparer les protéines communes aux quatre ensembles. Ne pas fusionner les cohortes avant d’avoir figé les cibles, les populations et les versions ELN.',
 '## Sources et reproduction',
 'Voir PROTOCOLE.md, results/sources.json et les manifests par cohorte. Les dictionnaires et Table5 proviennent des fichiers locaux. La recherche web a retrouvé la publication et le dépôt FunMap, sans résoudre le temps zéro : https://www.nature.com/articles/s43018-026-01175-6 ; https://github.com/bzhanglab/funmap_aml. Les pages locales des méthodes décrivent les corrections et la population mais ne lèvent pas la contradiction entre les deux colonnes de durée.',
 'Exécution dans l’environnement Python du projet : prepare.py, test_pipeline.py, model.py, report.py. Le protocole est enregistré avant les scores ; les checkpoints refusent une reprise avec code/protocole modifié.'])
 (HERE/'SYNTHESE.md').write_text('\n\n'.join(report),encoding='utf-8')
 # HTML report uses local figures; no external scripts, fonts or data uploads.
 try:
  import markdown
  body=markdown.markdown('\n\n'.join(report),extensions=['tables'])
  (HERE/'RAPPORT.html').write_text('<!doctype html><html lang="fr"><meta charset="utf-8"><title>BeatAML et CPTAC</title><style>body{font:16px/1.6 Arial,sans-serif;max-width:1200px;margin:40px auto;padding:0 24px;color:#243244}h1,h2,h3{color:#243f60}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:8px;border-bottom:1px solid #dde3eb;text-align:left}th{background:#eef2f7}img{max-width:100%}a{color:#245c9b}</style>'+body+'</html>',encoding='utf-8')
 except ImportError:pass
 print('Rapport et tableaux terminés.')
if __name__=='__main__':main()
