from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,joblib
from sksurv.metrics import concordance_index_censored
from run_common import OUT,ROOT,BASE,CommonPreprocessor,core,MODELS
data=joblib.load(OUT/'common_prepared.joblib');p=pd.concat([x for x,c in data.values()]);c=pd.concat([c for x,c in data.values()]).loc[p.index]
for path,expected in json.loads((OUT/'sources.json').read_text()).items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected
checks=[]
for name in ['BeatAML','CPTAC']:
 old=pd.read_csv(BASE/'results'/name/'metrics.csv',keep_default_na=False)
 new=pd.read_csv(OUT/('separe_'+name)/'metrics.csv',keep_default_na=False)
 for metric in ['harrell','uno36','brier12','brier24']:
  np.testing.assert_allclose(old.loc[old.model.eq('clinical'),metric].astype(float),new.loc[new.model.eq('clinical'),metric].astype(float),rtol=1e-10,atol=1e-10)
for mode in ['separe_'+n for n in data]+['regroupe']+['transfert_'+n for n in data]:
 files=sorted((OUT/mode).glob('fold_*.joblib'));transfer=mode.startswith('transfert_')
 assert len(files)==(1 if transfer else 5)
 expected=set(c.index if mode=='regroupe' else data[mode.split('_',1)[1]][1].index)
 observed=[];failures=[];model_folds=0
 for file in files:
  d=joblib.load(file);tr=d['train_ids'];te=d['test_ids'];observed+=te
  assert set(tr).isdisjoint(te) and set(d['preprocessor'].training_ids)==set(tr)
  for s in d['inner_splits']:
   assert set(s['train_ids']).isdisjoint(s['test_ids']);assert set(s['train_ids'])|set(s['test_ids'])==set(tr)
  ca=c.loc[tr];cb=c.loc[te];pb=p.loc[te];pre=d['preprocessor'];design,adapt=pre.transform(pb,cb,adapt=transfer)
  if transfer:
   assert set(ca.cohort).isdisjoint(cb.cohort)
   assert sum(x['n_unlabeled_proteomes'] for x in adapt)==len(cb)
   assert all(x['outcomes_used'] is False for x in adapt)
  else:assert not adapt
  for group,sc in pre.scalers.items():
   raw=p.loc[ca.index[ca.platform.eq(group)],pre.genes]
   np.testing.assert_allclose(pre.medians[group],raw.median(),atol=1e-12)
   np.testing.assert_allclose(sc.mean_,raw.fillna(raw.median()).mean().to_numpy(),rtol=1e-10,atol=1e-10)
  pred=pd.DataFrame(d['predictions']);metrics=pd.DataFrame(d['metrics']).set_index(['cohort','model'])
  missing=set(['null']+MODELS)-set(pred.model)
  outer_errors={x['model'] for x in d['errors'] if x['stage']=='outer'}
  assert missing==outer_errors
  failures.extend({'fold':d['fold'],'model':m} for m in sorted(missing))
  model_folds+=pred.model.nunique()
  for model,pp in pred.groupby('model'):
   assert set(pp.ID)==set(te) and pp.ID.is_unique
   pp=pp.set_index('ID').loc[te]
   if model=='null':risk=np.zeros(len(cb))
   else:
    choice=next(x for x in d['choices'] if x['model']==model)
    risk=d['models'][model].predict(core.design(design,model,choice))
   np.testing.assert_allclose(risk,pp.risk,rtol=1e-10,atol=1e-10)
   for cohort in cb.cohort.unique():
    mask=cb.cohort.eq(cohort);obs=metrics.loc[(cohort,model)]
    if transfer:new={'harrell':concordance_index_censored(cb.loc[mask,'event'],cb.loc[mask,'time'],risk[mask])[0]}
    else:
     train=ca.cohort.eq(cohort)
     new,_=core.metrics(core.outcomes(ca[train]),core.outcomes(cb[mask]),risk[mask],pp.loc[mask,['survival12','survival24']].to_numpy())
    for key,val in new.items():assert (pd.isna(obs[key]) and val is None) or np.isclose(obs[key],val,rtol=1e-10,atol=1e-12)
 assert set(observed)==expected and len(observed)==len(expected)
 checks.append({'experience':mode,'patients_testes':len(expected),'folds':len(files),'modeles_plis_valides':model_folds,'echecs_explicites':failures,'verification':'OK pour les résultats disponibles; échecs exclus' if failures else 'OK'})
(OUT/'verification.json').write_text(json.dumps(checks,indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
