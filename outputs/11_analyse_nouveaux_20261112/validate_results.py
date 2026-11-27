"""Validate disjoint folds, held-out coverage, feature fitting and stored metric predictions."""
import json,hashlib
import joblib
import numpy as np
import pandas as pd
from model import Preprocessor,OUT,outcomes,metrics,MODELS
data=joblib.load(OUT/'prepared.joblib');checks=[]
from prepare import ROOT
for path,expected_hash in json.loads((OUT/'sources.json').read_text()).items():
 assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected_hash,'Source modified: '+path
mapping=pd.read_csv(OUT/'cptac_correspondance_echantillons.csv')
selected=mapping[mapping.selected_specimen]
assert selected['case'].is_unique and selected.mapping_unique.all() and selected.ms_use.all()
assert 'C3L-04764' not in set(selected['case'])
for name in ['BeatAML','CPTAC','CPTAC_sensitivity']:
 p,c=data['CPTAC' if name.startswith('CPTAC') else name]
 if name.endswith('sensitivity'):c=c.copy();c['time']=c.alternative_time
 expected=['null']+(['clinical','pca_combined'] if name.endswith('sensitivity') else MODELS)
 test_ids=[];nmodels=0
 for path in sorted((OUT/name).glob('fold_*.joblib')):
  d=joblib.load(path);train=set(d['train_ids']);test=set(d['test_ids']);test_ids+=d['test_ids']
  assert train.isdisjoint(test) and train|test==set(c.index)
  assert set(d['preprocessor'].training_ids)==train
  for split in d['inner_splits']:
   assert set(split['train']).isdisjoint(split['test'])
   assert set(split['train'])|set(split['test'])==train
   assert set(split['test']).isdisjoint(test)
  pp=pd.DataFrame(d['predictions']);mm=pd.DataFrame(d['metrics']).set_index('model')
  assert set(pp.model)==set(expected), (name,d['fold'],'missing model')
  for model,s in pp.groupby('model'):
   assert not s.ID.duplicated().any() and set(s.ID)==test
   assert np.isfinite(s.risk).all()
   assert s[['survival12','survival24']].ge(0).all().all() and s[['survival12','survival24']].le(1).all().all()
   assert (s.survival12>=s.survival24-1e-12).all()
   a=c.loc[d['train_ids']];b=c.loc[s.ID]
   assert np.array_equal(s.event,b.event) and np.allclose(s.time,b.time)
   recalculated,_=metrics(outcomes(a),outcomes(b),s.risk.to_numpy(),s[['survival12','survival24']].to_numpy())
   for k,v in recalculated.items():
    old=mm.loc[model,k]
    assert (pd.isna(old) and v is None) or np.isclose(old,v,rtol=1e-10,atol=1e-12)
   nmodels+=1
 assert len(test_ids)==len(c) and len(set(test_ids))==len(c)
 checks.append({'cohort':name,'patients':len(c),'outer_folds':5,'model_fold_evaluations':nmodels,'all_checks':'OK'})
for fold in range(1,6):
 a=joblib.load(OUT/'CPTAC'/f'fold_{fold}.joblib');b=joblib.load(OUT/'CPTAC_sensitivity'/f'fold_{fold}.joblib')
 assert a['train_ids']==b['train_ids'] and a['test_ids']==b['test_ids']
(OUT/'verification.json').write_text(json.dumps(checks,indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
