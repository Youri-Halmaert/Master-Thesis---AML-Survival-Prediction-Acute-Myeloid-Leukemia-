from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd,joblib
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sksurv.metrics import concordance_index_censored
from lifelines import KaplanMeierFitter
from threadpoolctl import threadpool_limits
HERE=Path(__file__).parent;OUT=HERE/'results';ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
BASE=ROOT/'outputs/11_analyse_nouveaux_20261112';sys.path.insert(0,str(BASE))
import model as core
MODELS=['clinical','pca_proteomic','pca_combined'];SEED=20261112
class CommonPreprocessor(core.Preprocessor):
 def fit(self,p,c):
  assert p.index.equals(c.index)
  self.training_ids=list(c.index);self.age_median=float(c.age.median());eligible=np.ones(p.shape[1],bool)
  for group in sorted(c.platform.unique()):
   x=p.loc[c.platform.eq(group)]
   eligible&=(x.notna().mean().ge(.8)&x.std(ddof=0).gt(1e-12)).to_numpy()
  self.genes=list(p.columns[eligible]);assert len(self.genes)>=15
  self.medians={};self.scalers={}
  for group in sorted(c.platform.unique()):
   x=p.loc[c.platform.eq(group),self.genes];self.medians[group]=x.median()
   self.scalers[group]=StandardScaler().fit(x.fillna(self.medians[group]))
  self.cs=StandardScaler().fit(self.clinical(c))
  z,_=self.protein_transform(p,c,False)
  self.pca=PCA(n_components=15,svd_solver='randomized',random_state=SEED).fit(z)
  return self
 def protein_transform(self,p,c,adapt):
  z=np.empty((len(p),len(self.genes)));audit=[]
  for group in sorted(c.platform.unique()):
   mask=c.platform.eq(group).to_numpy();x=p.loc[mask,self.genes]
   if group in self.scalers:med=self.medians[group];sc=self.scalers[group]
   else:
    if not adapt:raise ValueError('Unseen platform without declared adaptation: '+group)
    med=x.median()
    if med.isna().any():raise ValueError('All-missing gene in target platform')
    sc=StandardScaler().fit(x.fillna(med));audit.append({'platform':group,'n_unlabeled_proteomes':len(x),'target_ids':list(x.index),'outcomes_used':False})
   z[mask]=sc.transform(x.fillna(med))
  assert np.isfinite(z).all()
  return z,audit
 def transform(self,p,c,adapt=False):
  assert p.index.equals(c.index)
  z,audit=self.protein_transform(p,c,adapt)
  return {'clinical':self.cs.transform(self.clinical(c)),'protein':z,'pca':self.pca.transform(z)},audit
def split(p,c,n,seed):
 strata=c.platform.astype(str)+'_'+c.event.astype(int).astype(str)
 assert strata.value_counts().min()>=n
 return StratifiedKFold(n,shuffle=True,random_state=seed).split(p,strata)
def inner_score(ca,cb,risk):
 scores=[]
 for group in sorted(cb.cohort.unique()):
  a=ca.cohort.eq(group);b=cb.cohort.eq(group)
  scores.append(core.uno(core.outcomes(ca[a]),core.outcomes(cb[b]),risk[b.to_numpy()]))
 if not np.isfinite(scores).all():raise ValueError('Nonfinite macro score')
 return float(np.mean(scores))
def fit_fold(name,fold,pa,ca,pb,cb,transfer):
 folder=OUT/name;folder.mkdir(exist_ok=True);check=folder/f'fold_{fold}.joblib'
 if check.exists():return
 assert set(pa.index).isdisjoint(pb.index)
 tuning=[];errors=[];inner_splits=[];ya=core.outcomes(ca)
 for inner,(a,b) in enumerate(split(pa,ca,3,SEED+fold),1):
  pre=CommonPreprocessor().fit(pa.iloc[a],ca.iloc[a]);da,_=pre.transform(pa.iloc[a],ca.iloc[a]);db,_=pre.transform(pa.iloc[b],ca.iloc[b])
  inner_splits.append({'inner':inner,'train_ids':list(ca.index[a]),'test_ids':list(ca.index[b]),'n_proteins':len(pre.genes)})
  for model in MODELS:
   for k,params in enumerate(core.grid(model)):
    try:
     m=core.fit(model,params,core.design(da,model,params),ya[a]);r=m.predict(core.design(db,model,params))
     score=inner_score(ca.iloc[a],ca.iloc[b],r)
     tuning.append({'model':model,'candidate':k,'inner':inner,'score':score})
    except (ValueError,RuntimeError,ArithmeticError) as e:errors.append({'stage':'inner','model':model,'candidate':k,'inner':inner,'error':str(e)})
  print(name,'fold',fold,'inner',inner,'done',flush=True)
 pre=CommonPreprocessor().fit(pa,ca);da,_=pre.transform(pa,ca);db,adaptation=pre.transform(pb,cb,adapt=transfer)
 predictions=[];metrics=[];choices=[];models={}
 for model in ['null']+MODELS:
  try:
   if model=='null':
    m=KaplanMeierFitter().fit(ca.time,ca.event);risk=np.zeros(len(cb));prob=np.tile(m.predict([12.,24.]).to_numpy(),(len(cb),1))
   else:
    t=pd.DataFrame([r for r in tuning if r['model']==model]);assert not t.empty,'No candidates'
    scores=t.groupby('candidate').score.agg(['mean','count']);scores=scores[scores['count'].eq(3)]
    if scores.empty:raise RuntimeError('No candidate valid on all 3 folds and cohorts')
    k=int(scores.sort_values('mean',ascending=False,kind='stable').index[0]);params=core.grid(model)[k]
    m=core.fit(model,params,core.design(da,model,params),ya,baseline=True);risk=m.predict(core.design(db,model,params))
    prob=core.predict_survival(m,core.design(db,model,params)) if not transfer else np.full((len(cb),2),np.nan)
    choices.append({'model':model,**params,'inner_macro_uno36':float(scores.loc[k,'mean']),'n_genes':len(pre.genes)})
   models[model]=m
   for cohort in sorted(cb.cohort.unique()):
    b=cb.cohort.eq(cohort);a=ca.cohort.eq(cohort)
    if transfer:
     met={'harrell':float(concordance_index_censored(cb.loc[b,'event'],cb.loc[b,'time'],risk[b])[0]),'uno36':None,'brier12':None,'brier24':None}
    else:
     met,err=core.metrics(core.outcomes(ca[a]),core.outcomes(cb[b]),risk[b],prob[b])
     errors.extend({'stage':'metric','model':model,'cohort':cohort,'error':e} for e in err)
    metrics.append({'cohort':cohort,'model':model,'n':int(b.sum()),'events':int(cb.loc[b,'event'].sum()),**met})
   for j,(id_,r) in enumerate(cb.iterrows()):
    predictions.append({'ID':id_,'cohort':r.cohort,'platform':r.platform,'model':model,'time':float(r.time),'event':bool(r.event),'risk':float(risk[j]),'survival12':None if transfer else float(prob[j,0]),'survival24':None if transfer else float(prob[j,1]),'eln':r.eln,'sex':r.sex,'age_group':r.age_group})
  except (ValueError,RuntimeError,ArithmeticError,AssertionError) as e:errors.append({'stage':'outer','model':model,'error':str(e)})
 joblib.dump({'name':name,'fold':fold,'train_ids':list(ca.index),'test_ids':list(cb.index),'inner_splits':inner_splits,'preprocessor':pre,'models':models,'metrics':metrics,'predictions':predictions,'choices':choices,'tuning':tuning,'errors':errors,'adaptation':adaptation},check,compress=3)
 print(name,'fold',fold,'COMPLETE','metric_rows',len(metrics),'errors',len(errors),flush=True)
def export(name):
 for key in ['metrics','predictions','choices','tuning','errors']:
  rows=[]
  for path in sorted((OUT/name).glob('fold_*.joblib')):
   d=joblib.load(path);rows.extend({'fold':d['fold'],**r} for r in d[key])
  pd.DataFrame(rows).to_csv(OUT/name/(key+'.csv'),index=False,encoding='utf-8-sig')
def main():
 data=joblib.load(OUT/'common_prepared.joblib');p=pd.concat([x for x,y in data.values()]);c=pd.concat([y for x,y in data.values()]).loc[p.index]
 assert p.index.is_unique and len(c)==912
 manifest={'sources':json.loads((OUT/'sources.json').read_text()),'hashes':{str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in [HERE/'prepare_common.py',HERE/'run_common.py',HERE/'PROTOCOLE_COMMUN.md',BASE/'model.py']},'seed':SEED,'n':len(c),'events':int(c.event.sum()),'genes':list(p.columns),'grids':{m:core.grid(m) for m in MODELS}}
 mf=OUT/'manifest.json'
 if mf.exists():assert json.loads(mf.read_text())==manifest,'Modified common experiment'
 else:mf.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
 modes=sys.argv[1:] or ['separe_BeatAML','separe_CPTAC','separe_Allemagne','separe_Chine','regroupe']+['transfert_'+n for n in data]
 for name in modes:
  if name.startswith('transfert_'):
   target=name.removeprefix('transfert_');b=c.cohort.eq(target);fit_fold(name,1,p[~b],c[~b],p[b],c[b],True)
  else:
   pp,cc=(p,c) if name=='regroupe' else data[name.removeprefix('separe_')]
   for fold,(a,b) in enumerate(split(pp,cc,5,SEED),1):fit_fold(name,fold,pp.iloc[a],cc.iloc[a],pp.iloc[b],cc.iloc[b],False)
  export(name)
if __name__=='__main__':
 with threadpool_limits(limits=2):main()
