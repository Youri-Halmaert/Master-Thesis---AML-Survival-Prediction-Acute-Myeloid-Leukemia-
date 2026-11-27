"""Evaluate frozen out-of-fold predictions; no fit, tuning or label imputation."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import json,hashlib,sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
OUT=Path(__file__).resolve().parent
B=500;SEED=20261118
sources={}
def source(rel):
 p=ROOT/rel;sources[rel]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def csv(rel,**kwargs):return pd.read_csv(source(rel),**kwargs)
selection=json.loads(source('outputs/16_recapitulatif_20261118/recap_data.json').read_text(encoding='utf-8'))['selected']
assert len(selection)==28
def clean(c):
 c=c.copy();c.index=c.index.astype(str);assert c.index.is_unique
 c['sex']=c.sex.astype('string').str.strip().str.lower().map({'m':'Homme','f':'Femme'}).fillna('Manquant')
 c['eln']=c.eln.astype('string').str.strip().fillna('Manquant').replace({'Missing':'Manquant'})
 c['age_group']=pd.cut(c.age,[-np.inf,40,60,np.inf],right=False,labels=['<40','40–59','≥60']).astype('string').fillna('Manquant')
 assert c.time.notna().all() and c.time.gt(0).all()
 assert c.event.isin([0,1,False,True]).all();c.event=c.event.astype(bool)
 return c
de=pd.read_excel(source('données allemandes/Data S1 Discovery Cohort.xlsx'),sheet_name='Clinical Characteristics').set_index('ID')
dv=csv('outputs/04_impute_sexe_remission_validation/clinique_validation_evaluation.csv',index_col='ID')
de=pd.concat([de,dv]).rename(columns={'Sex':'sex','Age at Diagnosis [Years]':'age','ELN2017':'eln','OS [months]':'time','Death Event':'event'})
assert de.CR1.isin(['CR1','no CR1']).all();de['cr1']=de.CR1.eq('CR1').astype(int)
cn=pd.read_excel(source('données chinoises/blood_bld-2024-027692-mmc2.xlsx'),header=1).set_index('Sample_ID').rename(columns={'Sex':'sex','Age':'age','ELN_risk_2017':'eln','OS_status':'event'})
cn['time']=cn.OS/30.4375
clin={'Allemagne':clean(de),'Chine':clean(cn)}
for name in ['BeatAML','CPTAC']:
 clin[name]=clean(csv(f'outputs/11_analyse_nouveaux_20261112/results/{name.lower()}_clinique_preparee.csv',index_col='ID'))
pred={}
pred['Allemagne']=csv('outputs/08_optimisation/predictions.csv')
cnp=csv('outputs/09_chine_modeles/predictions.csv',dtype={'protocol':str})
pred['Chine']=cnp[cnp.endpoint.eq('OS')&cnp.protocol.eq('08')].assign(task='survival')
for name in ['BeatAML','CPTAC']:
 pred[name]=csv(f'outputs/11_analyse_nouveaux_20261112/results/{name}/predictions.csv').rename(columns={'survival12':'survival_12','survival24':'survival_24'}).assign(repeat=1,task='survival')

def matrices(c,risk,fold):
 t=c.time.to_numpy();e=c.event.to_numpy();risk=np.asarray(risk);fold=np.asarray(fold)
 directed=((t[:,None]<t[None,:])|((t[:,None]==t[None,:])&~e[None,:]))&e[:,None]
 comparable=np.triu((directed|directed.T)&(fold[:,None]==fold[None,:]),1).astype(float)
 diff=risk[:,None]-risk[None,:];tie=np.abs(diff)<=1e-8
 concordant=(directed&(diff>1e-8))|(directed.T&(diff< -1e-8))
 numer=np.triu((concordant+.5*tie)*comparable,1)
 return numer,comparable
def auc(y,p):
 pos=np.asarray(p)[np.asarray(y)==1];neg=np.asarray(p)[np.asarray(y)==0]
 return float(((pos[:,None]>neg).sum()+.5*(pos[:,None]==neg).sum())/(len(pos)*len(neg))) if len(pos) and len(neg) else np.nan
def binary(y,decision,p):
 y=np.asarray(y,dtype=bool);q=np.asarray(decision,dtype=bool);p=np.asarray(p,float)
 tp=int((y&q).sum());tn=int((~y&~q).sum());fp=int((~y&q).sum());fn=int((y&~q).sum())
 sens=tp/(tp+fn) if tp+fn else np.nan;spec=tn/(tn+fp) if tn+fp else np.nan
 return dict(vp=tp,vn=tn,fp=fp,fn=fn,bien_classes=tp+tn,mal_classes=fp+fn,accuracy=(tp+tn)/len(y) if len(y) else np.nan,sensibilite=sens,specificite=spec,balanced_accuracy=(sens+spec)/2,auc=auc(y,p),brier=float(np.mean((p-y)**2)) if len(y) else np.nan)
def mean_or_na(v):return float(np.mean(v)) if np.isfinite(v).all() else np.nan
def groups(c):
 yield 'Tous','Tous',c.index
 for var,label in [('eln','ELN'),('age_group','Âge'),('sex','Sexe')]:
  for group,sub in c.groupby(var,sort=True,dropna=False):yield label,str(group),sub.index
def flags(n,pos,neg=None):
 out=[]
 if n<20:out.append('n<20')
 if pos<5:out.append('<5 événements/positifs')
 if neg is not None and neg<5:out.append('<5 négatifs')
 return '; '.join(out)

# Meaningful edge checks: censoring, ties, subgroup class absence and age boundaries.
test=pd.DataFrame({'time':[1.,2.,2.],'event':[True,True,False]})
nn,dd=matrices(test,[3,2,1],[1,1,1]);assert dd.sum()==3 and nn.sum()==3
nn,dd=matrices(test,[1,1,1],[1,1,1]);assert nn.sum()/dd.sum()==.5
nn,dd=matrices(test,[3,2,1],[1,2,3]);assert dd.sum()==0
assert np.isnan(binary([1,1],[1,0],[.8,.2])['balanced_accuracy'])
assert binary([1,0],[1,0],[.8,.2])['accuracy']==1
tt=np.array([6,12,12,24]);ee=np.array([False,False,True,False]);known=(tt>=12)|(ee&(tt<=12));assert known.tolist()==[False,True,True,True]

survival=[];horizons=[];remission=[];details=[];checks=[]
for chosen in selection:
 name=chosen['cohort'];task=chosen['task'];model=chosen['model'];c=clin[name]
 p=pred[name];p=p[p.model.eq(model)&p.task.eq('survival' if task=='OS' else 'remission')].copy()
 assert len(c)==chosen['n'] and p['repeat'].nunique()==chosen['reps']
 assert not p.duplicated(['ID','repeat']).any()
 reps=[]
 for rep,pp in p.groupby('repeat'):
  pp=pp.set_index('ID');assert set(pp.index)==set(c.index);pp=pp.loc[c.index]
  assert pp.fold.nunique()==5 and np.isfinite(pp.risk if task=='OS' else pp.probability_CR1).all()
  if task=='OS':assert pp[['survival_12','survival_24']].ge(0).all().all() and pp[['survival_12','survival_24']].le(1).all().all()
  else:np.testing.assert_array_equal(pp.predicted_CR1,pp.probability_CR1.ge(pp.threshold).astype(int))
  reps.append((int(rep),pp))
 checks.append({'cohorte':name,'cible':task,'modele':model,'patients':len(c),'repetitions':len(reps),'lignes':len(p),'jointure':'exacte'})
 for variable,group,ids in groups(c):
  cc=c.loc[ids];n=len(cc)
  base=dict(cohorte=name,modele=model,libelle=chosen['label'],selection=chosen['role'],variable=variable,groupe=group,n=n,repetitions=len(reps))
  weights=np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=B).astype(float)
  if task=='OS':
   scores=[];pairnums=[];boot=[]
   for rep,pp in reps:
    q=pp.loc[ids];nn,dd=matrices(cc,q.risk,q.fold);pairs=dd.sum();score=nn.sum()/pairs if pairs else np.nan
    scores.append(score);pairnums.append(pairs)
    den=np.einsum('bi,bi->b',weights@dd,weights);numer=np.einsum('bi,bi->b',weights@nn,weights)
    boot.append(np.divide(numer,den,out=np.full(B,np.nan),where=den>0))
    details.append(dict(base,cible='OS',repeat=rep,cindex=score,paires=int(pairs)))
   bs=np.mean(boot,axis=0);valid=bs[np.isfinite(bs)];lo,hi=np.quantile(valid,[.025,.975]) if len(valid)>=400 else (np.nan,np.nan)
   sr=dict(base,deces=int(cc.event.sum()),censures=int((~cc.event).sum()),cindex=mean_or_na(scores),ic95_bas=float(lo),ic95_haut=float(hi),bootstrap_valides=len(valid),paires_min=int(min(pairnums)),paires_max=int(max(pairnums)),repetitions_estimables=int(np.isfinite(scores).sum()),alerte=flags(n,int(cc.event.sum())))
   if not np.isfinite(sr['cindex']):sr['alerte']+='; C-index non estimable sur toutes les répétitions'
   survival.append(sr)
   for horizon in [12,24]:
    known=cc.time.ge(horizon)|(cc.event&cc.time.le(horizon));yy=(cc.event&cc.time.le(horizon))[known];metrics=[]
    for rep,pp in reps:
     probability=1-pp.loc[ids,f'survival_{horizon}'][known]
     mm=binary(yy,probability.ge(.5),probability);metrics.append(mm)
     details.append(dict(base,cible=f'Décès à {horizon} mois',repeat=rep,**mm))
    av={k:mean_or_na([m[k] for m in metrics]) for k in metrics[0]}
    assert abs(av['bien_classes']+av['mal_classes']-known.sum())<1e-9
    horizons.append(dict(base,horizon_mois=horizon,n_evaluables=int(known.sum()),n_non_evaluables=int((~known).sum()),deces_horizon=int(yy.sum()),vivants_horizon=int((~yy).sum()),**av,alerte=flags(int(known.sum()),int(yy.sum()),int((~yy).sum()))))
  else:
   yy=cc.cr1;ms=[];bootstrap=[]
   for rep,pp in reps:
    q=pp.loc[ids];mm=binary(yy,q.predicted_CR1,q.probability_CR1);ms.append(mm);details.append(dict(base,cible='CR1',repeat=rep,**mm))
    correct=(yy.to_numpy()==q.predicted_CR1.to_numpy()).astype(float);bootstrap.append(weights@correct/n)
   av={k:mean_or_na([m[k] for m in ms]) for k in ms[0]};lo,hi=np.quantile(np.mean(bootstrap,axis=0),[.025,.975])
   assert abs(av['bien_classes']+av['mal_classes']-n)<1e-9
   remission.append(dict(base,cr1=int(yy.sum()),non_cr1=int((1-yy).sum()),**av,ic95_accuracy_bas=float(lo),ic95_accuracy_haut=float(hi),alerte=flags(n,int(yy.sum()),int((1-yy).sum()))))
 print(name,task,model,'OK',flush=True)

s=pd.DataFrame(survival);h=pd.DataFrame(horizons);r=pd.DataFrame(remission)
# Independent agreement with pre-existing within-fold summaries for the two newer cohorts.
for name in ['BeatAML','CPTAC']:
 old=csv(f'outputs/11_analyse_nouveaux_20261112/results/{name}/resultats_sous_groupes.csv')
 old.variable=old.variable.replace({'eln':'ELN','sex':'Sexe','age_group':'Âge'})
 old.groupe=old.groupe.replace({'f':'Femme','m':'Homme','40-59':'40–59','>=60':'≥60','Missing':'Manquant'})
 joined=s[s.cohorte.eq(name)].merge(old,left_on=['modele','variable','groupe'],right_on=['model','variable','groupe'],validate='one_to_one')
 assert len(joined)==len(s[s.cohorte.eq(name)])
 np.testing.assert_allclose(joined.cindex,joined.cindex_intra_plis,atol=1e-12,equal_nan=True)
# Each category partitions all subjects, including missing values; no repeated-patient inflation.
for frame in [s,r]:
 for _,g in frame.groupby(['cohorte','modele']):
  total=int(g[g.variable.eq('Tous')].n.iloc[0])
  for var in ['ELN','Âge','Sexe']:assert g[g.variable.eq(var)].n.sum()==total

for frame,filename in [(s,'survie_classement.csv'),(h,'survie_erreurs_12_24_mois.csv'),(r,'remission_cr1.csv'),(pd.DataFrame(details),'scores_par_repetition.csv')]:frame.to_csv(OUT/filename,index=False,encoding='utf-8-sig')
def records(frame):return json.loads(frame.to_json(orient='records',force_ascii=False))
(OUT/'sous_groupes.json').write_text(json.dumps({'survival':records(s),'horizons':records(h),'remission':records(r),'selection':selection,'root':str(ROOT),'bootstrap':B},ensure_ascii=False,allow_nan=False),encoding='utf-8')
(OUT/'verification.json').write_text(json.dumps({'coverage':checks,'source_sha256':sources,'rows':{'survival':len(s),'horizons':len(h),'remission':len(r)},'checks':['28 sélections couvertes','Jointures exactes, un patient par répétition','Partition complète ELN/sexe/âge','Confusions réconciliées','Censure avant horizon exclue','Cas limites événements, censures et égalités testés','Concordance BeatAML/CPTAC égale aux scores archivés à 1e-12'],'bootstrap_seed':SEED,'bootstrap_replicates':B},ensure_ascii=False,indent=2),encoding='utf-8')
print('COMPLETE',len(s),len(h),len(r),flush=True)
