"""Three prespecified survival learners on the fixed German 29-protein panel."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='2'
import sys,json,hashlib,importlib.metadata,time
from pathlib import Path
import numpy as np,pandas as pd,joblib
from threadpoolctl import threadpool_limits
from sksurv.ensemble import GradientBoostingSurvivalAnalysis,RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.metrics import brier_score,concordance_index_censored
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
OUT=Path(__file__).resolve().parent
REF=ROOT/'outputs/panel29_cox_20261125'
sys.path.insert(0,str(ROOT))
from src import aml_pool as pool,aml_imputed_validation as old,aml_optimisation as opt
GENES=json.loads((REF/'manifest.json').read_text())['genes']
H=[6.,12.,18.,24.]
METRICS=['uno_cindex_36','harrell_cindex','brier_6','brier_12','brier_18','brier_24']
GRIDS={
'boosting':[dict(depth=d,trees=n,learning_rate=lr) for d in [1,2] for n in [100,300] for lr in [.03,.1]],
'elastic_net':[dict(l1_ratio=r,fraction=f) for r in [.1,.5,.9] for f in [1.,.5,.2,.1,.05,.01]],
'rsf':[dict(leaf=l,depth=d,max_features=f) for l,d,f in [(5,None,'sqrt'),(10,None,'sqrt'),(20,None,'sqrt'),(5,3,1.0),(10,3,1.0),(20,3,1.0),(10,None,.5),(20,None,.5)]]}
LABELS={'boosting':'Clinical + 29 proteins / Survival boosting','elastic_net':'Clinical + 29 proteins / Cox Elastic Net','rsf':'Clinical + 29 proteins / RSF'}
def dump(name,obj):(OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p,c=pool.load_data(ROOT);p=p[GENES]
assert p.shape==(252,29) and len(set(GENES))==29 and int(c['Death Event'].sum())==98
audit=json.loads((ROOT/'outputs/08_optimisation/audit_partitions.json').read_text())
sources=[ROOT/'outputs/04_impute_sexe_remission_validation/prepared.joblib',ROOT/'outputs/04_impute_sexe_remission_validation/clinique_validation_evaluation.csv',
ROOT/'outputs/08_optimisation/audit_partitions.json',REF/'manifest.json',REF/'comparaison_modeles.csv',REF/'metrics_par_pli.csv',REF/'predictions.csv',
ROOT/'src/aml_pool.py',ROOT/'src/aml_imputed_validation.py',ROOT/'src/aml_optimisation.py']
manifest=dict(genes=GENES,clinical=['age','sex','ELN'],cohort_predictor=False,grids=GRIDS,n=252,deaths=98,seed=20261125,
validation='archived 3 repeats x 5 outer x 3 inner',selection='mean inner Uno36; all 3 folds; ties grid order',
normalization='same as panel29 Cox; train-only by German platform; published imputation unchanged',
rsf_trees=200,boosting_leaf=10,boosting_subsample=.8,elastic_net_penalty='all predictors penalized; alpha_max training-specific; no clinical exemption',
source_sha256={str(s):sha(s) for s in sources},script_sha256=sha(Path(__file__)),
versions={v:importlib.metadata.version(v) for v in ['numpy','pandas','scikit-learn','scikit-survival']})
if (OUT/'manifest.json').exists():assert json.loads((OUT/'manifest.json').read_text(encoding='utf-8'))==manifest
dump('manifest.json',manifest)
def prep(a,b):
 pre=pool.PoolPreprocessor().fit(p.loc[a],c.loc[a]);assert pre.genes==GENES
 ac,ap=pre.transform(p.loc[a],c.loc[a]);bc,bp=pre.transform(p.loc[b],c.loc[b])
 x,z=np.column_stack([ac[:,:4],ap]),np.column_stack([bc[:,:4],bp])
 assert x.shape[1]==z.shape[1]==33
 return pre,x,z
def fit(name,param,x,cc,seed,notes,context,cache,baseline=False):
 if name=='boosting':
  m=GradientBoostingSurvivalAnalysis(loss='coxph',n_estimators=param['trees'],learning_rate=param['learning_rate'],
   max_depth=param['depth'],min_samples_leaf=10,subsample=.8,random_state=seed)
 elif name=='rsf':
  m=RandomSurvivalForest(n_estimators=200,min_samples_leaf=param['leaf'],max_depth=param['depth'],
   max_features=param['max_features'],n_jobs=2,random_state=seed,low_memory=False)
 else:
  ratio=param['l1_ratio']
  if ratio not in cache:
   probe=old.checked_fit(CoxnetSurvivalAnalysis(l1_ratio=ratio,n_alphas=2,alpha_min_ratio=.01,max_iter=200000,tol=1e-7),
    x,old.outcomes(cc),context+'/alpha_max',notes)
   cache[ratio]=float(probe.alphas_[0]);assert np.isfinite(cache[ratio]) and cache[ratio]>0
  m=CoxnetSurvivalAnalysis(l1_ratio=ratio,alphas=[cache[ratio]*param['fraction']],max_iter=200000,tol=1e-7,fit_baseline_model=baseline)
 return old.checked_fit(m,x,old.outcomes(cc),context,notes)
def scores(a,b,risk,surv):
 ya,yb=old.outcomes(c.loc[a]),old.outcomes(c.loc[b])
 br=brier_score(old.censored(ya),old.censored(yb),surv,H)[1]
 return dict(uno_cindex_36=old.uno(ya,yb,risk),harrell_cindex=float(concordance_index_censored(yb['event'],yb['time'],risk)[0]),
 **{f'brier_{int(t)}':float(v) for t,v in zip(H,br)})
refpred=pd.read_csv(REF/'predictions.csv');refpred=refpred[refpred.model.eq('panel29_clinical3')]
refmet=pd.read_csv(REF/'metrics_par_pli.csv');refmet=refmet[refmet.model.eq('panel29_clinical3')]
bundles=[];start=time.monotonic()
with threadpool_limits(limits=2):
 for split in audit:
  rep,fold=split['repeat'],split['fold'];path=OUT/f'repeat_{rep}_fold_{fold}.joblib'
  if path.exists():
   bundle=joblib.load(path);assert bundle['manifest']==manifest;bundles.append(bundle);continue
  a,b=split['train_ids'],split['test_ids'];assert not set(a)&set(b) and set(a)|set(b)==set(c.index)
  tuning=[];failures=[];notes=[];chosen=[];metrics=[];predictions=[];models={}
  for inner in split['inner']:
   ia,ib=inner['train_ids'],inner['test_ids'];assert not set(ia)&set(ib) and set(ia)|set(ib)==set(a)
   pre,x,z=prep(ia,ib);cache={};seed=20261125+rep*100+fold*10+inner['inner']
   for name,grid in GRIDS.items():
    for candidate,param in enumerate(grid):
     try:
      m=fit(name,param,x,c.loc[ia],seed,notes,f'{rep}/{fold}/{inner["inner"]}/{name}/{candidate}',cache)
      score=old.uno(old.outcomes(c.loc[ia]),old.outcomes(c.loc[ib]),m.predict(z));assert np.isfinite(score)
      tuning.append(dict(model=name,inner=inner['inner'],candidate=candidate,score=score))
     except (RuntimeError,ValueError,ArithmeticError) as e:
      failures.append(dict(model=name,inner=inner['inner'],candidate=candidate,error=str(e)))
   print(f'Repeat {rep}/3 fold {fold}/5 inner {inner["inner"]}/3 complete ({time.monotonic()-start:.0f}s)',flush=True)
  pre,x,z=prep(a,b);cache={}
  # Check identical features, preprocessing and archived Cox predictions.
  previous=joblib.load(REF/f'repeat_{rep}_fold_{fold}.joblib')
  rc,rp=previous['preprocessor'].transform(p.loc[b],c.loc[b]);np.testing.assert_allclose(z,np.column_stack([rc[:,:4],rp]),atol=1e-12)
  ridge=previous['models']['panel29_clinical3'];rr=ridge.predict(z);ss=np.array([f(H) for f in ridge.predict_survival_function(z)])
  oldp=refpred[refpred['repeat'].eq(rep)&refpred.fold.eq(fold)].set_index('ID').loc[b]
  np.testing.assert_allclose(rr,oldp.risk,atol=1e-9)
  np.testing.assert_allclose(ss,oldp[[f'survival_{int(t)}' for t in H]],atol=1e-9)
  check=scores(a,b,rr,ss);oldm=refmet[refmet['repeat'].eq(rep)&refmet.fold.eq(fold)].iloc[0]
  for k in METRICS:np.testing.assert_allclose(check[k],oldm[k],atol=1e-10)
  del previous
  for name,grid in GRIDS.items():
   candidate,score=opt.select_candidate([r for r in tuning if r['model']==name]);param=grid[candidate]
   m=fit(name,param,x,c.loc[a],20261125+rep*100+fold*10,notes,f'{rep}/{fold}/{name}/outer',cache,True)
   risk=m.predict(z);surv=np.array([f(H) for f in m.predict_survival_function(z)])
   assert np.isfinite(risk).all() and np.isfinite(surv).all() and ((surv>=0)&(surv<=1)).all() and (np.diff(surv,axis=1)<=1e-12).all()
   base=dict(repeat=rep,fold=fold,model=name);metrics.append(dict(base,n=len(b),**scores(a,b,risk,surv)))
   choice=dict(base,candidate=candidate,params=param,inner_uno36=score)
   if name=='elastic_net':choice.update(alpha=float(m.alphas_[0]),nonzero=int(np.count_nonzero(m.coef_)),nonzero_proteins=int(np.count_nonzero(m.coef_[4:])))
   chosen.append(choice);models[name]=m
   q=pd.DataFrame(dict(ID=b,risk=risk,time=c.loc[b,'OS [months]'].to_numpy(),event=c.loc[b,'Death Event'].to_numpy()))
   for j,t in enumerate(H):q[f'survival_{int(t)}']=surv[:,j]
   for k,v in base.items():q[k]=v
   predictions.append(q)
  bundle=dict(manifest=manifest,split=split,preprocessor=pre,models=models,metrics=metrics,choices=chosen,tuning=tuning,
    failures=failures,warnings=notes,predictions=pd.concat(predictions))
  joblib.dump(bundle,path,compress=3);bundles.append(bundle)
  print(f'OUTER COMPLETE {rep}/{fold}; archived Cox reproduced; '+str({r['model']:round(r['uno_cindex_36'],4) for r in metrics}),flush=True)
metrics=pd.DataFrame([r for b in bundles for r in b['metrics']]);pred=pd.concat([b['predictions'] for b in bundles],ignore_index=True)
assert len(metrics)==45 and len(pred)==2268 and not pred.duplicated(['model','repeat','ID']).any()
assert pred.groupby(['model','repeat']).size().eq(252).all()
for split in audit:
 for name in GRIDS:
  q=pred[pred.model.eq(name)&pred['repeat'].eq(split['repeat'])&pred.fold.eq(split['fold'])].set_index('ID').loc[split['test_ids']]
  vals=scores(split['train_ids'],split['test_ids'],q.risk.to_numpy(),q[[f'survival_{int(t)}' for t in H]].to_numpy())
  r=metrics[metrics.model.eq(name)&metrics['repeat'].eq(split['repeat'])&metrics.fold.eq(split['fold'])].iloc[0]
  for k,v in vals.items():np.testing.assert_allclose(v,r[k],atol=1e-12)
repstats=metrics.groupby(['model','repeat'])[METRICS].mean().reset_index()
summary=repstats.groupby('model')[METRICS].mean()
comparison=pd.DataFrame([dict(model=LABELS[n],source='New: age, sex, ELN; no cohort',**summary.loc[n].to_dict()) for n in GRIDS])
comparison=pd.concat([comparison,pd.read_csv(REF/'comparaison_modeles.csv')],ignore_index=True)
for filename,df in [('comparaison_modeles.csv',comparison),('metrics_par_pli.csv',metrics),('predictions.csv',pred),
 ('scores_par_repetition.csv',repstats),('choices.csv',pd.DataFrame([r for b in bundles for r in b['choices']]))]:
 df.to_csv(OUT/filename,index=False,encoding='utf-8-sig')
dump('tuning.json',[dict(repeat=b['split']['repeat'],fold=b['split']['fold'],**r) for b in bundles for r in b['tuning']])
dump('failures.json',[dict(repeat=b['split']['repeat'],fold=b['split']['fold'],**r) for b in bundles for r in b['failures']])
dump('warnings.json',[r for b in bundles for r in b['warnings']])
dump('verification.json',dict(n=252,deaths=98,proteins=29,features=33,outer_evaluations=45,predictions=2268,
same_outer_and_inner_splits=True,all29_retained_in_preprocessing=True,archived_cox_predictions_and_all_metrics_reproduced=True,
metrics_recomputed_from_oof_predictions=True,one_prediction_per_patient_repeat_model=True,
numeric_failures=sum(len(b['failures']) for b in bundles),elapsed_seconds=time.monotonic()-start))
print(comparison.to_string(index=False),flush=True)
