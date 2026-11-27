"""Nested survival validation. No test-fitted preprocessing or cross-fold risk mixing."""
from pathlib import Path
import json, warnings, hashlib, sys, importlib.metadata
import numpy as np
import pandas as pd
import joblib
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.exceptions import ConvergenceWarning
from sksurv.util import Surv
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest
from sksurv.metrics import concordance_index_censored,concordance_index_ipcw,brier_score
from lifelines import KaplanMeierFitter
from threadpoolctl import threadpool_limits
HERE=Path(__file__).parent;OUT=HERE/'results';SEED=20261112
MODELS=['clinical','linear_proteomic','linear_combined','pca_proteomic','pca_combined','forest_proteomic','forest_combined']
def outcomes(c):return Surv.from_arrays(c.event,c.time)
def capped(y):
 y=y.copy();y['event']&=y['time']<=48;y['time']=np.minimum(y['time'],48);return y
def uno(a,b,r):return float(concordance_index_ipcw(capped(a),capped(b),r,tau=36)[0])
def grid(name):
 if name=='clinical':return [{'alpha':a} for a in [10.,1.,.1]]
 if name.startswith('linear'):return [{'fraction':f} for f in [1.,.5,.2,.1]]
 if name.startswith('pca'):return [{'components':n,'alpha':a} for n in [5,15] for a in [10.,1.]]
 return [{'leaf':l} for l in [15,5]]
class Preprocessor:
 def clinical(self,c):
  a=c.age.fillna(self.age_median).to_numpy();e=c.eln
  return np.column_stack([a/10,c.sex.eq('m'),e.eq('Intermediate'),e.eq('Adverse'),~e.isin(['Favorable','Intermediate','Adverse']),c.age.isna()]).astype(float)
 def fit(self,p,c):
  assert p.index.equals(c.index)
  self.training_ids=list(p.index);self.age_median=float(c.age.median())
  cols=p.columns[p.notna().mean().ge(.8)];self.medians=p[cols].median()
  x=p[cols].fillna(self.medians);self.genes=list(cols[x.std(ddof=0).gt(1e-12)])
  if len(self.genes)<15:raise ValueError('Insufficient observed variable genes')
  self.medians=self.medians[self.genes];self.ps=StandardScaler().fit(x[self.genes])
  self.cs=StandardScaler().fit(self.clinical(c))
  self.pca=PCA(n_components=15,svd_solver='randomized',random_state=SEED).fit(self.ps.transform(x[self.genes]))
  return self
 def transform(self,p,c):
  assert p.index.equals(c.index)
  z=self.ps.transform(p[self.genes].fillna(self.medians))
  return {'clinical':self.cs.transform(self.clinical(c)),'protein':z,'pca':self.pca.transform(z)}
def design(d,name,params):
 if name=='clinical':return d['clinical']
 z=d['pca'][:,:params['components']] if name.startswith('pca') else d['protein']
 return np.column_stack([d['clinical'],z]) if name.endswith('combined') else z
def checked(model,x,y):
 with warnings.catch_warnings(record=True) as caught:
  warnings.simplefilter('always');model.fit(x,y)
 if any(issubclass(w.category,(ConvergenceWarning,RuntimeWarning)) for w in caught):
  raise RuntimeError('; '.join(str(w.message) for w in caught))
 return model
def fit(name,params,x,y,baseline=False):
 if name=='clinical' or name.startswith('pca'):return checked(CoxPHSurvivalAnalysis(alpha=params['alpha']),x,y)
 if name.startswith('forest'):return checked(RandomSurvivalForest(n_estimators=200,min_samples_leaf=params['leaf'],max_features='sqrt',n_jobs=2,random_state=SEED),x,y)
 kwargs=dict(l1_ratio=.5,max_iter=10000,tol=1e-6)
 probe=checked(CoxnetSurvivalAnalysis(n_alphas=2,alpha_min_ratio=.95,**kwargs),x,y)
 fs=[f for f in [1.,.5,.2,.1] if f>=params['fraction']]
 m=checked(CoxnetSurvivalAnalysis(alphas=probe.alphas_[0]*np.array(fs),fit_baseline_model=baseline,**kwargs),x,y)
 if len(m.alphas_)!=len(fs):raise RuntimeError('Truncated penalty path')
 return m
def metrics(ya,yb,risk,prob):
 out={};errors=[]
 for label,fn in [('harrell',lambda:concordance_index_censored(yb['event'],yb['time'],risk)[0]),('uno36',lambda:uno(ya,yb,risk))]:
  try:out[label]=float(fn())
  except (ValueError,ArithmeticError) as e:out[label]=None;errors.append(label+': '+str(e))
 for j,t in enumerate([12.,24.]):
  try:out[f'brier{int(t)}']=float(brier_score(capped(ya),capped(yb),prob[:,j,None],[t])[1][0])
  except (ValueError,ArithmeticError) as e:out[f'brier{int(t)}']=None;errors.append(f'brier{t}: '+str(e))
 return out,errors
def predict_survival(model,x):
 functions=model.predict_survival_function(x);out=np.full((len(x),2),np.nan)
 for i,fn in enumerate(functions):
  for j,t in enumerate([12.,24.]):
   if fn.domain[0]<=t<=fn.domain[1]:out[i,j]=float(fn(t))
 return out
def run(name,p,c,models=None):
 models=models or MODELS;target=OUT/name;target.mkdir(exist_ok=True)
 y=outcomes(c)
 manifest={'dataset':name,'seed':SEED,'models':models,'grids':{n:grid(n) for n in models},'patient_ids':list(c.index),'n_events':int(c.event.sum()),'versions':{s:importlib.metadata.version(s) for s in ['scikit-learn','scikit-survival','numpy','pandas']},'hashes':{s:hashlib.sha256((HERE/s).read_bytes()).hexdigest() for s in ['model.py','prepare.py','PROTOCOLE.md']},'sources':json.loads((OUT/'sources.json').read_text())}
 mf=target/'manifest.json'
 if mf.exists():assert json.loads(mf.read_text())==manifest,'Manifest changed; use new output folder'
 else:mf.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
 for fold,(ia,ib) in enumerate(StratifiedKFold(5,shuffle=True,random_state=SEED).split(p,c.event),1):
  check=target/f'fold_{fold}.joblib'
  if check.exists():continue
  pa,pb,ca,cb=p.iloc[ia],p.iloc[ib],c.iloc[ia],c.iloc[ib];ya,yb=y[ia],y[ib]
  tuning=[];errors=[];splits=[]
  for inner,(ja,jb) in enumerate(StratifiedKFold(3,shuffle=True,random_state=SEED+fold).split(pa,ca.event),1):
   pre=Preprocessor().fit(pa.iloc[ja],ca.iloc[ja]);da=pre.transform(pa.iloc[ja],ca.iloc[ja]);db=pre.transform(pa.iloc[jb],ca.iloc[jb])
   assert set(pre.training_ids).isdisjoint(ca.index[jb]) and set(ca.index).isdisjoint(cb.index)
   splits.append({'inner':inner,'train':list(ca.index[ja]),'test':list(ca.index[jb]),'proteins':len(pre.genes)})
   for model in models:
    for k,params in enumerate(grid(model)):
     try:
      m=fit(model,params,design(da,model,params),ya[ja]);r=m.predict(design(db,model,params));score=uno(ya[ja],ya[jb],r)
      if not np.isfinite(score):raise ValueError('Nonfinite validation score')
      tuning.append({'model':model,'candidate':k,'inner':inner,'score':score})
     except (ValueError,RuntimeError,ArithmeticError) as e:errors.append({'stage':'inner','model':model,'candidate':k,'inner':inner,'error':str(e)})
   print(name,'fold',fold,'inner',inner,'done',flush=True)
  pre=Preprocessor().fit(pa,ca);da=pre.transform(pa,ca);db=pre.transform(pb,cb)
  rows=[];preds=[];choices=[];fitted={}
  for model in ['null']+models:
   try:
    params={}
    if model=='null':
     km=KaplanMeierFitter().fit(ca.time,ca.event);risk=np.zeros(len(cb));prob=np.tile(km.predict([12,24]).to_numpy(),(len(cb),1));fitted[model]=km
    else:
     ts=pd.DataFrame([r for r in tuning if r['model']==model])
     if ts.empty:raise RuntimeError('No valid inner candidates')
     scores=ts.groupby('candidate').score.agg(['mean','count']);scores=scores[scores['count'].eq(3)]
     if scores.empty:raise RuntimeError('No candidate valid in all 3 inner folds')
     best=int(scores.sort_values('mean',ascending=False,kind='stable').index[0]);params=grid(model)[best]
     m=fit(model,params,design(da,model,params),ya,baseline=True);risk=m.predict(design(db,model,params));prob=predict_survival(m,design(db,model,params));fitted[model]=m
     choices.append({'model':model,**params,'inner_score':float(scores.loc[best,'mean']),'n_proteins':len(pre.genes)})
    met,err=metrics(ya,yb,risk,prob);rows.append({'model':model,'n':len(cb),'events':int(cb.event.sum()),**met})
    errors.extend({'stage':'metric','model':model,'error':e} for e in err)
    for j,(id_,r) in enumerate(cb.iterrows()):preds.append({'ID':id_,'model':model,'risk':float(risk[j]),'survival12':float(prob[j,0]),'survival24':float(prob[j,1]),'time':float(r.time),'event':bool(r.event),'eln':r.eln,'sex':r.sex,'age_group':r.age_group,'lost_followup':bool(r.lost_followup)})
   except (ValueError,RuntimeError,ArithmeticError) as e:errors.append({'stage':'outer','model':model,'error':str(e)})
  joblib.dump({'fold':fold,'metrics':rows,'predictions':preds,'choices':choices,'tuning':tuning,'errors':errors,'inner_splits':splits,'train_ids':list(ca.index),'test_ids':list(cb.index),'preprocessor':pre,'models':fitted},check,compress=3)
  print(name,'fold',fold,'COMPLETE','models',len(rows),'errors',len(errors),flush=True)
 export(name)
def export(name):
 target=OUT/name
 for key in ['metrics','predictions','choices','tuning','errors']:
  rows=[]
  for p in sorted(target.glob('fold_*.joblib')):
   d=joblib.load(p);rows.extend({'fold':d['fold'],**r} for r in d[key])
  pd.DataFrame(rows).to_csv(target/(key+'.csv'),index=False,encoding='utf-8-sig')
def main():
 data=joblib.load(OUT/'prepared.joblib')
 for name in sys.argv[1:] or ['BeatAML','CPTAC','CPTAC_sensitivity']:
  if name=='CPTAC_sensitivity':
   p,c=data['CPTAC'];c=c.copy()
   # Require identical population; otherwise do not silently alter sensitivity estimand.
   assert c.alternative_time.notna().all() and c.alternative_time.gt(0).all(),'Alternative time not valid for identical population'
   c['time']=c.alternative_time;run(name,p,c,['clinical','pca_combined'])
  else:run(name,*data[name])
if __name__=='__main__':
 with threadpool_limits(limits=2):main()
