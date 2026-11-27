"""German-only nested Cox ridge for the fixed 29-protein panel."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='2'
import sys,json,hashlib,importlib.metadata
from pathlib import Path
import numpy as np,pandas as pd,joblib
from threadpoolctl import threadpool_limits
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import brier_score,concordance_index_censored
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from src import aml_pool as pool,aml_imputed_validation as old,aml_optimisation as opt
TOP23='FLT3 KMT2A NPM1 RUNX1 CD34 IDH1 KIT IDH2 CD33 BCL2 AKT1 NRAS CBFB MYH11 NUP98 MPO MTOR NFKB1 CD38 ETV6 BCR KRAS MAPK1'.split()
ADDED='CD47 FAM49B CSK NUP88 TPR MRPL19'.split()
GENES=TOP23+ADDED
assert len(GENES)==len(set(GENES))==29
ALPHAS=[100.,10.,1.,.1,.01]
H=[6.,12.,18.,24.]
MODELS=['panel29_clinical3','panel29_clinical_cohort','clinical3','clinical5_reproduction']
LABELS={'panel29_clinical3':'Clinical + 29 proteins / Cox',
'panel29_clinical_cohort':'Clinical + cohort + 29 proteins / Cox',
'clinical3':'Clinical (age, sex, ELN) / Cox',
'clinical5_reproduction':'Clinical / Cox (historical reproduction)'}
METRICS=['uno_cindex_36','harrell_cindex','brier_6','brier_12','brier_18','brier_24']
def dump(name,obj): (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
p,c=pool.load_data(ROOT);p=p[GENES]
assert p.shape==(252,29) and int(c['Death Event'].sum())==98
audit=json.loads((ROOT/'outputs/08_optimisation/audit_partitions.json').read_text())
sources=['outputs/04_impute_sexe_remission_validation/prepared.joblib','outputs/04_impute_sexe_remission_validation/clinique_validation_evaluation.csv',
'outputs/04_impute_sexe_remission_validation/correspondance_proteines.csv','outputs/08_optimisation/audit_partitions.json',
'outputs/08_optimisation/metrics.csv','outputs/08_optimisation/predictions.csv','outputs/08_optimisation/choices.csv',
'outputs/19_survie_horizons_20261118/comparaison_horizons.csv','src/aml_pool.py','src/aml_imputed_validation.py','src/aml_optimisation.py']
manifest={'genes':GENES,'clinical_primary':['age','sex','ELN'],'cohort_predictor_primary':False,
'normalization':'Within discovery/validation platform, trained on training patients only; clinical scaling global training',
'alpha_grid':ALPHAS,'selection':'maximum mean inner Uno36, all 3 folds required, strongest penalty wins exact ties',
'validation':'archived 3 repeats x 5 outer x 3 inner','horizons':H,'n':252,'deaths':98,
'source_sha256':{s:sha(ROOT/s) for s in sources},'script_sha256':sha(Path(__file__)),
'versions':{v:importlib.metadata.version(v) for v in ['numpy','pandas','scikit-learn','scikit-survival']}}
if (OUT/'manifest.json').exists(): assert json.loads((OUT/'manifest.json').read_text(encoding='utf-8'))==manifest
dump('manifest.json',manifest)
mapping=pd.read_csv(ROOT/'outputs/04_impute_sexe_remission_validation/correspondance_proteines.csv').set_index('gene')
mapping.loc[GENES].assign(panel_origin=['Top23']*23+['Previous panels']*6).to_csv(OUT/'panel29.csv',encoding='utf-8-sig')
def design(cp,pp,name):
 if name=='panel29_clinical3':return np.column_stack([cp[:,:4],pp])
 if name=='panel29_clinical_cohort':return np.column_stack([cp,pp])
 if name=='clinical3':return cp[:,:4]
 return cp
def fit(x,cc,alpha,context,notes):
 return old.checked_fit(CoxPHSurvivalAnalysis(alpha=alpha,n_iter=200),x,old.outcomes(cc),context,notes)
def score(ca,cb,risk,surv):
 ya,yb=old.outcomes(ca),old.outcomes(cb)
 br=brier_score(old.censored(ya),old.censored(yb),surv,H)[1]
 return dict(uno_cindex_36=old.uno(ya,yb,risk),harrell_cindex=float(concordance_index_censored(yb['event'],yb['time'],risk)[0]),
 **{f'brier_{int(t)}':float(v) for t,v in zip(H,br)})
historical=pd.read_csv(ROOT/'outputs/08_optimisation/metrics.csv')
historical=historical[historical.task.eq('survival')&historical.cohort.eq('all')]
hp=pd.read_csv(ROOT/'outputs/08_optimisation/predictions.csv')
hp=hp[hp.task.eq('survival')&hp.model.eq('clinical_linear')]
hc=pd.read_csv(ROOT/'outputs/08_optimisation/choices.csv')
hc=hc[hc.task.eq('survival')&hc.model.eq('clinical_linear')]
bundles=[]
with threadpool_limits(limits=2):
 for split in audit:
  rep,fold=split['repeat'],split['fold'];path=OUT/f'repeat_{rep}_fold_{fold}.joblib'
  if path.exists():
   b=joblib.load(path);assert b['manifest']==manifest;bundles.append(b);continue
  a,b=split['train_ids'],split['test_ids']
  assert not set(a)&set(b) and set(a)|set(b)==set(c.index)
  tuning=[];failures=[];notes=[];chosen=[];rows=[];predictions=[];coefficients=[];models={}
  for inner in split['inner']:
   ia,ib=inner['train_ids'],inner['test_ids'];assert not set(ia)&set(ib) and set(ia)|set(ib)==set(a)
   pre=pool.PoolPreprocessor().fit(p.loc[ia],c.loc[ia]);assert pre.genes==GENES
   ac,ap=pre.transform(p.loc[ia],c.loc[ia]);bc,bp=pre.transform(p.loc[ib],c.loc[ib])
   for name in MODELS:
    for candidate,alpha in enumerate(ALPHAS):
     try:
      m=fit(design(ac,ap,name),c.loc[ia],alpha,f'{rep}/{fold}/{inner["inner"]}/{name}/{alpha}',notes)
      v=old.uno(old.outcomes(c.loc[ia]),old.outcomes(c.loc[ib]),m.predict(design(bc,bp,name)))
      assert np.isfinite(v)
      tuning.append(dict(model=name,inner=inner['inner'],candidate=candidate,alpha=alpha,score=v))
     except (RuntimeError,ValueError,ArithmeticError) as e:
      failures.append(dict(model=name,inner=inner['inner'],alpha=alpha,error=str(e)))
  pre=pool.PoolPreprocessor().fit(p.loc[a],c.loc[a]);assert pre.genes==GENES
  ac,ap=pre.transform(p.loc[a],c.loc[a]);bc,bp=pre.transform(p.loc[b],c.loc[b])
  for name in MODELS:
   cand,inner_score=opt.select_candidate([r for r in tuning if r['model']==name]);alpha=ALPHAS[cand]
   m=fit(design(ac,ap,name),c.loc[a],alpha,f'{rep}/{fold}/{name}/outer',notes)
   x=design(bc,bp,name);risk=m.predict(x);surv=np.array([f(H) for f in m.predict_survival_function(x)])
   assert np.isfinite(surv).all() and ((surv>=0)&(surv<=1)).all() and (np.diff(surv,axis=1)<=1e-12).all()
   scores=score(c.loc[a],c.loc[b],risk,surv)
   base=dict(repeat=rep,fold=fold,model=name)
   rows.append(dict(base,n=len(b),**scores));chosen.append(dict(base,alpha=alpha,inner_uno36=inner_score))
   pr=pd.DataFrame(dict(ID=b,risk=risk,time=c.loc[b,'OS [months]'].to_numpy(),event=c.loc[b,'Death Event'].to_numpy()))
   for j,t in enumerate(H):pr[f'survival_{int(t)}']=surv[:,j]
   for k,v in base.items():pr[k]=v
   predictions.append(pr);models[name]=m
   names=pool.CLINICAL[:4] if name in ['panel29_clinical3','clinical3'] else pool.CLINICAL
   if name.startswith('panel29'):names=names+GENES
   coefficients.extend([dict(base,variable=g,beta=float(v)) for g,v in zip(names,m.coef_)])
   if name=='clinical5_reproduction':
    ref=historical[historical.model.eq('clinical_linear')&historical['repeat'].eq(rep)&historical.fold.eq(fold)].iloc[0]
    for k in ['uno_cindex_36','harrell_cindex','brier_12','brier_24']:np.testing.assert_allclose(scores[k],ref[k],atol=1e-10,rtol=1e-8)
    refp=hp[hp['repeat'].eq(rep)&hp.fold.eq(fold)].set_index('ID').loc[b]
    np.testing.assert_allclose(risk,refp.risk,atol=1e-9,rtol=1e-8)
    np.testing.assert_allclose(surv[:,[1,3]],refp[['survival_12','survival_24']],atol=1e-9,rtol=1e-8)
    assert alpha==hc[hc['repeat'].eq(rep)&hc.fold.eq(fold)].alpha.iloc[0]
  bundle=dict(manifest=manifest,split=split,preprocessor=pre,models=models,metrics=rows,choices=chosen,tuning=tuning,
              failures=failures,warnings=notes,predictions=pd.concat(predictions),coefficients=coefficients)
  joblib.dump(bundle,path);bundles.append(bundle)
  print(f'Repeat {rep}/3 fold {fold}/5 complete; primary Uno={rows[0]["uno_cindex_36"]:.4f}; historical control reproduced',flush=True)
metrics=pd.DataFrame([r for b in bundles for r in b['metrics']]);pred=pd.concat([b['predictions'] for b in bundles],ignore_index=True)
assert not pred.duplicated(['model','repeat','ID']).any()
assert pred.groupby(['model','repeat']).size().eq(252).all()
recomputed=[]
for split in audit:
 for name in MODELS:
  q=pred[pred.model.eq(name)&pred['repeat'].eq(split['repeat'])&pred.fold.eq(split['fold'])].set_index('ID').loc[split['test_ids']]
  vals=score(c.loc[split['train_ids']],c.loc[split['test_ids']],q.risk.to_numpy(),q[[f'survival_{int(t)}' for t in H]].to_numpy())
  rec=metrics[metrics.model.eq(name)&metrics['repeat'].eq(split['repeat'])&metrics.fold.eq(split['fold'])].iloc[0]
  for k,v in vals.items():np.testing.assert_allclose(v,rec[k],atol=1e-12)
summary=metrics.groupby(['model','repeat'])[METRICS].mean().groupby('model').mean()
horizons=pd.read_csv(ROOT/'outputs/19_survie_horizons_20261118/comparaison_horizons.csv')
comparators=[('pca_linear','Clinical + PCA / Cox'),('therapeutic_forest','Clinical + BCL2/CD47 / RSF'),('pathways_forest','Clinical + pathways / RSF'),
('mito_forest','Clinical + Mito-5 / RSF'),('clinical_forest','Clinical / RSF'),('clinical_linear','Clinical / Cox')]
comparison=[dict(model=LABELS['panel29_clinical3'],source='New: age, sex, ELN',**summary.loc['panel29_clinical3'].to_dict())]
for name,label in comparators:
 ref=historical[historical.model.eq(name)].groupby('repeat')[['uno_cindex_36','harrell_cindex']].mean().mean().to_dict()
 hh=horizons[horizons.cohorte.eq('Allemagne')&horizons.modele.eq(name)].set_index('horizon')
 ref.update({f'brier_{int(t)}':float(hh.loc[t,'brier_ipcw']) for t in H})
 comparison.append(dict(model=label,source='Historical: age, sex, ELN, cohort',**ref))
for name in ['panel29_clinical_cohort','clinical3']:
 comparison.append(dict(model=LABELS[name],source='New sensitivity/control',**summary.loc[name].to_dict()))
comparison=pd.DataFrame(comparison)
expected=np.array([[.671,.676,.111,.172,.195,.209],[.665,.673,.104,.161,.181,.205],[.661,.667,.102,.169,.190,.210],
 [.660,.668,.106,.171,.193,.211],[.651,.664,.102,.170,.192,.214],[.652,.661,.106,.169,.187,.206]])
np.testing.assert_allclose(comparison.iloc[1:7][METRICS].round(3),expected,atol=1e-12)
for file,frame in [('comparaison_modeles.csv',comparison),('metrics_par_pli.csv',metrics),('predictions.csv',pred),
('scores_par_repetition.csv',metrics.groupby(['model','repeat'])[METRICS].mean().reset_index()),
('choices.csv',pd.DataFrame([r for b in bundles for r in b['choices']])),
('coefficients_par_pli.csv',pd.DataFrame([r for b in bundles for r in b['coefficients']]))]:
 frame.to_csv(OUT/file,index=False,encoding='utf-8-sig')
dump('failures.json',[dict(repeat=b['split']['repeat'],fold=b['split']['fold'],**r) for b in bundles for r in b['failures']])
dump('warnings.json',[r for b in bundles for r in b['warnings']])
dump('verification.json',dict(n_patients=252,deaths=98,genes=29,outer_folds=15,predictions=len(pred),all29_retained_every_training=True,
 historical_clinical_reproduced=True,all_six_reference_rows_reproduced_at_3_decimals=True,
metrics_recomputed_from_predictions=True,one_oof_prediction_per_patient_repeat_model=True,
failures=sum(len(b['failures']) for b in bundles)))
print(comparison.to_string(index=False),flush=True)
