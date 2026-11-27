"""Paired separated/pooled nested validation on the exact common proteome."""
import os
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='2'
from pathlib import Path
import sys,json,hashlib,warnings,time
import numpy as np,pandas as pd,joblib
from scipy.optimize import minimize
from scipy.special import logsumexp
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.exceptions import ConvergenceWarning
from sksurv.linear_model import CoxnetSurvivalAnalysis,CoxPHSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest
from sksurv.metrics import concordance_index_censored,concordance_index_ipcw,brier_score,cumulative_dynamic_auc
from sksurv.util import Surv
from threadpoolctl import threadpool_limits
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche');OUT=Path(__file__).resolve().parent
SEED=20261118;H=np.array([6.,12.,18.,24.]);COHORTS=['Allemagne','Chine','BeatAML','CPTAC']
MODELS=['clinical_linear','clinical_forest','pca_combined','pca_proteomic','therapeutic_linear','therapeutic_forest','pathways_linear','pathways_forest','linear_combined','linear_proteomic','forest_proteomic']
LABELS={'clinical_linear':'Clinique · Cox ridge','clinical_forest':'Clinique · forêt de survie','pca_combined':'Clinique + PCA · Cox ridge','pca_proteomic':'PCA seule · Cox ridge','therapeutic_linear':'Clinique + BCL2/CD47 · Cox ridge','therapeutic_forest':'Clinique + BCL2/CD47 · forêt','pathways_linear':'Clinique + voies biologiques · Cox ridge','pathways_forest':'Clinique + voies biologiques · forêt','linear_combined':'Clinique + protéome · Cox Elastic Net','linear_proteomic':'Protéome seul · Cox Elastic Net','forest_proteomic':'Protéome seul · forêt de survie'}
def grid(model):
 if model in ['linear_combined','linear_proteomic']:return [{'fraction':f} for f in [1.,.5,.2,.1]]
 if 'forest' in model:return [{'leaf':n} for n in [5,15]]
 if model.startswith('pca'):return [{'components':n,'alpha':a} for n in [5,15] for a in [1.,10.]]
 return [{'alpha':a} for a in [.1,1.,10.,100.]]
def y(c):return Surv.from_arrays(c.event.astype(bool),c.time.astype(float))
def cap(a):
 a=a.copy();a['event']&=a['time']<=48;a['time']=np.minimum(a['time'],48);return a
def uno(ca,cb,r):return float(concordance_index_ipcw(cap(y(ca)),cap(y(cb)),r,tau=36)[0])
def balanced_splits(c,n,seed):
 # Split each cohort separately, allowing exact matching with the pooled partitions.
 fold=pd.Series(-1,index=c.index,dtype=int)
 for cohort in COHORTS:
  cc=c[c.cohort.eq(cohort)]
  if len(cc)==0:continue
  strata=cc.platform.astype(str)+'_'+cc.event.astype(int).astype(str)
  assert strata.value_counts().min()>=n
  for k,(_,b) in enumerate(StratifiedKFold(n,shuffle=True,random_state=seed).split(cc,strata),1):fold.loc[cc.index[b]]=k
 assert fold.ge(1).all();return fold

class StableCox:
 """Breslow ridge objective, with a numerically stable log-sum-exp fallback."""
 def __init__(self,alpha):self.alpha=alpha
 def fit(self,x,c):
  order=np.argsort(-c.time.to_numpy(),kind='stable');x=np.asarray(x)[order];tt=c.time.to_numpy()[order];e=c.event.to_numpy(dtype=bool)[order]
  et,counts=np.unique(tt[e],return_counts=True);end=np.searchsorted(-tt,-et,side='right')-1
  def objective(beta,stable=False):
   eta=x@beta;loss=.5*self.alpha*(beta@beta)-eta[e].sum();grad=self.alpha*beta-x[e].sum(axis=0)
   if stable:
    for k,count in zip(end,counts):
     den=logsumexp(eta[:k+1]);loss+=count*den;grad+=count*(np.exp(eta[:k+1]-den)@x[:k+1])
   else:
    offset=eta.max();w=np.exp(eta-offset);den=np.cumsum(w)[end]
    if (den<=0).any():return objective(beta,True)
    num=np.cumsum(w[:,None]*x,axis=0)[end];loss+=counts@(np.log(den)+offset);grad+=(counts/den)@num
   return loss,grad
  result=minimize(objective,np.zeros(x.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-7,'maxiter':2000})
  if not np.isfinite(result.fun) or np.max(abs(result.jac))>1e-3:result=minimize(lambda b:objective(b,True),result.x,jac=True,method='BFGS',options={'gtol':1e-6,'maxiter':2000})
  if not np.isfinite(result.fun) or np.max(abs(result.jac))>1e-3:raise RuntimeError('Cox gradient not converged')
  self.coef_=result.x;eta=x@self.coef_;inc=np.array([np.exp(np.log(cnt)-logsumexp(eta[:k+1])) for k,cnt in zip(end,counts)])
  self.baseline=np.array([inc[et<=t].sum() for t in H]);self.gradient=float(np.max(abs(result.jac)));return self
 def predict(self,x):return np.asarray(x)@self.coef_
 def probability(self,x):
  risk=self.predict(x);return np.exp(-np.exp(np.clip(risk,-700,700))[:,None]*self.baseline)

class Preprocessor:
 def clinical(self,c):
  age=c.age.fillna(self.age_median).to_numpy();e=c.eln
  return np.column_stack([age/10,c.sex.eq('m'),e.eq('Intermediate'),e.eq('Adverse'),~e.isin(['Favorable','Intermediate','Adverse']),c.age.isna()]).astype(float)
 def fit(self,p,c,pathways):
  assert p.index.equals(c.index);self.training_ids=list(c.index);self.age_median=float(c.age.median());keep=np.ones(len(p.columns),bool)
  for platform,ids in c.groupby('platform').groups.items():
   sub=p.loc[ids];keep&=(sub.notna().mean().ge(.8)&sub.std(ddof=0).gt(1e-12)).to_numpy()
  self.genes=list(p.columns[keep]);assert len(self.genes)>=15;self.med={};self.ps={}
  for platform,ids in c.groupby('platform').groups.items():
   z=p.loc[ids,self.genes];self.med[platform]=z.median();self.ps[platform]=StandardScaler().fit(z.fillna(self.med[platform]))
  self.cs=StandardScaler().fit(self.clinical(c));self.targets=[self.genes.index(g) for g in ['BCL2','CD47']]
  self.pathways=[[self.genes.index(g) for g in gs if g in self.genes] for gs in pathways.values()];assert all(len(i)>=3 for i in self.pathways)
  z=self.proteins(p,c);self.pathsc=StandardScaler().fit(np.column_stack([z[:,i].mean(axis=1) for i in self.pathways]))
  self.pca=PCA(n_components=15,svd_solver='randomized',random_state=SEED).fit(z);return self
 def proteins(self,p,c):
  z=np.empty((len(p),len(self.genes)))
  for platform,ids in c.groupby('platform').groups.items():
   pos=c.index.get_indexer(ids);z[pos]=self.ps[platform].transform(p.loc[ids,self.genes].fillna(self.med[platform]))
  assert np.isfinite(z).all();return z
 def transform(self,p,c):
  z=self.proteins(p,c);return {'clinical':self.cs.transform(self.clinical(c)),'protein':z,'pca':self.pca.transform(z),'targets':z[:,self.targets],'pathways':self.pathsc.transform(np.column_stack([z[:,i].mean(axis=1) for i in self.pathways]))}
def design(d,model,params):
 if model.startswith('clinical'):return d['clinical']
 if model.startswith('pca'):z=d['pca'][:,:params['components']]
 elif model.startswith('therapeutic'):z=d['targets']
 elif model.startswith('pathways'):z=d['pathways']
 else:z=d['protein']
 return z if model.endswith('proteomic') else np.column_stack([d['clinical'],z])
def fit(model,params,x,c,baseline):
 if model in ['linear_combined','linear_proteomic']:
  with warnings.catch_warnings(record=True) as caught:
   warnings.simplefilter('always');kw=dict(l1_ratio=.5,max_iter=100000,tol=1e-6)
   probe=CoxnetSurvivalAnalysis(n_alphas=2,alpha_min_ratio=.95,**kw).fit(x,y(c));fs=[f for f in [1.,.5,.2,.1] if f>=params['fraction']]
   m=CoxnetSurvivalAnalysis(alphas=probe.alphas_[0]*np.array(fs),fit_baseline_model=baseline,**kw).fit(x,y(c))
  bad=[str(w.message) for w in caught if issubclass(w.category,(ConvergenceWarning,RuntimeWarning))]
  if bad:raise RuntimeError('; '.join(bad))
  assert len(m.alphas_)==len(fs);return m
 if 'forest' in model:return RandomSurvivalForest(n_estimators=100,min_samples_leaf=params['leaf'],max_features='sqrt',n_jobs=2,random_state=SEED).fit(x,y(c))
 return StableCox(params['alpha']).fit(x,c)
def probability(m,x):
 if isinstance(m,StableCox):s=m.probability(x)
 else:s=np.array([f(H) for f in m.predict_survival_function(x)])
 assert np.isfinite(s).all() and (s>=0).all() and (s<=1).all() and (np.diff(s,axis=1)<=1e-10).all();return s
def macro_score(ca,cb,r):return float(np.mean([uno(ca[ca.cohort.eq(n)],cb[cb.cohort.eq(n)],r[cb.cohort.eq(n).to_numpy()]) for n in sorted(cb.cohort.unique())]))
def fit_fold(scope,fold,p,c,folds,pathways,manifest):
 folder=OUT/scope;folder.mkdir(exist_ok=True);dest=folder/f'fold_{fold}.joblib'
 if dest.exists():
  old=joblib.load(dest);assert old['manifest']==manifest,'Checkpoint mismatch';print(scope,fold,'déjà complet',flush=True);return
 mask=folds.ne(fold)&(True if scope=='Regroupe' else c.cohort.eq(scope));test=folds.eq(fold)&(True if scope=='Regroupe' else c.cohort.eq(scope))
 ca,cb=c[mask],c[test];pa,pb=p.loc[ca.index],p.loc[cb.index];assert set(ca.index).isdisjoint(cb.index)
 inner=balanced_splits(ca,3,SEED+fold);tuning=[];errors=[];audit=[]
 for k in [1,2,3]:
  a,b=inner.ne(k),inner.eq(k);ia,ib=ca[a],ca[b];pre=Preprocessor().fit(pa.loc[ia.index],ia,pathways);da,db=pre.transform(pa.loc[ia.index],ia),pre.transform(pa.loc[ib.index],ib)
  audit.append({'inner':k,'train_ids':list(ia.index),'test_ids':list(ib.index),'genes':len(pre.genes)})
  for model in MODELS:
   for j,params in enumerate(grid(model)):
    try:
     m=fit(model,params,design(da,model,params),ia,False);score=macro_score(ia,ib,m.predict(design(db,model,params)))
     if not np.isfinite(score):raise ValueError('Nonfinite inner score')
     tuning.append({'model':model,'candidate':j,'inner':k,'score':score})
    except (ValueError,RuntimeError,ArithmeticError,AssertionError) as e:errors.append({'stage':'inner','model':model,'candidate':j,'inner':k,'error':str(e)})
  print(scope,'pli',fold,'validation interne',k,'terminée',flush=True)
 pre=Preprocessor().fit(pa,ca,pathways);da,db=pre.transform(pa,ca),pre.transform(pb,cb);pred=[];metrics=[];choices=[]
 for model in MODELS:
  ts=pd.DataFrame([r for r in tuning if r['model']==model]);scores=ts.groupby('candidate').score.agg(['mean','count']) if len(ts) else pd.DataFrame()
  scores=scores[scores['count'].eq(3)] if len(scores) else scores
  if scores.empty:errors.append({'stage':'outer','model':model,'error':'No candidate valid in 3 inner folds'});continue
  j=int(scores.sort_values('mean',ascending=False,kind='stable').index[0]);params=grid(model)[j]
  try:
   m=fit(model,params,design(da,model,params),ca,True);x=design(db,model,params);risk=m.predict(x);s=probability(m,x)
   frame=pd.DataFrame({'ID':cb.index,'cohort':cb.cohort.to_numpy(),'model':model,'risk':risk,'time':cb.time.to_numpy(),'event':cb.event.to_numpy()})
   for it,t in enumerate(H):frame[f'survival_{int(t)}']=s[:,it]
   pred.append(frame)
   for cohort in sorted(cb.cohort.unique()):
    ma,mb=ca.cohort.eq(cohort),cb.cohort.eq(cohort);ac,bc=ca[ma],cb[mb];r=risk[mb];sp=s[mb];ya,yb=cap(y(ac)),cap(y(bc))
    for it,t in enumerate(H):
     row={'model':model,'cohort':cohort,'horizon':int(t),'n':len(bc)}
     for key,fn in [('brier',lambda:brier_score(ya,yb,sp[:,it,None],[t])[1][0]),('auc',lambda:cumulative_dynamic_auc(ya,yb,1-sp[:,it],[t])[0][0]),('uno36',lambda:uno(ac,bc,r)),('harrell',lambda:concordance_index_censored(bc.event.astype(bool),bc.time,r)[0])]:
      try:row[key]=float(fn())
      except (ValueError,ArithmeticError) as e:row[key]=np.nan;errors.append({'stage':'metric','model':model,'cohort':cohort,'horizon':int(t),'metric':key,'error':str(e)})
     metrics.append(row)
   choices.append({'model':model,'params':params,'inner_macro_uno36':float(scores.loc[j,'mean']),'genes':len(pre.genes),'gradient':getattr(m,'gradient',None)})
  except (ValueError,RuntimeError,ArithmeticError,AssertionError) as e:errors.append({'stage':'outer','model':model,'error':str(e)})
 result={'manifest':manifest,'scope':scope,'fold':fold,'train_ids':list(ca.index),'test_ids':list(cb.index),'inner':audit,'genes':pre.genes,'choices':choices,'tuning':tuning,'errors':errors,'metrics':metrics,'predictions':pd.concat(pred,ignore_index=True) if pred else pd.DataFrame()}
 joblib.dump(result,dest,compress=3);print(scope,'pli',fold,'SAUVEGARDÉ',len(choices),'modèles',len(errors),'incidents',flush=True)

def main():
 src=ROOT/'outputs/12_commun_4_cohortes_20261112/results/common_prepared.joblib';data=joblib.load(src);p=pd.concat([data[n][0] for n in COHORTS]);c=pd.concat([data[n][1] for n in COHORTS]).loc[p.index]
 assert p.shape==(912,3597) and p.index.is_unique and int(c.event.sum())==403 and p.columns.is_unique
 assert all(list(data[n][0].columns)==list(p.columns) for n in COHORTS)
 paths=pd.read_csv(ROOT/'outputs/08_optimisation/pathway_membership.csv');pathways={key:sorted(set(g.gene)&set(p.columns)) for key,g in paths.groupby('pathway')};assert len(pathways)==3
 assert 'FAM49B' not in p.columns and 'CYRIB' not in p.columns
 folds=balanced_splits(c,5,SEED)
 manifest={'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pathways_sha256':hashlib.sha256((ROOT/'outputs/08_optimisation/pathway_membership.csv').read_bytes()).hexdigest(),'seed':SEED,'models':MODELS,'grids':{m:grid(m) for m in MODELS},'n':912,'p':3597,'outer':5,'inner':3,'horizons':H.tolist(),'pathways':pathways}
 mf=OUT/'manifest.json'
 if mf.exists():assert json.loads(mf.read_text(encoding='utf-8'))==manifest
 else:
  mf.write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8');joblib.dump({'proteins':p,'clinical':c,'outer_fold':folds},OUT/'donnees_fusionnees.joblib',compress=3)
  c.assign(outer_fold=folds).to_csv(OUT/'clinique_et_partitions.csv',encoding='utf-8-sig');pd.DataFrame({'gene':p.columns}).to_csv(OUT/'proteines_communes.csv',index=False)
  pd.DataFrame([{'model':m,'reason':'FAM49B/CYRIB absent du panel commun ; Mito-5 non reproduit'} for m in ['mito_linear','mito_forest']]).to_csv(OUT/'modeles_indisponibles.csv',index=False,encoding='utf-8-sig')
 # Validate stable solver against an independent implementation on the actual clinical design.
 cc=c[c.cohort.eq('Allemagne')];pp=p.loc[cc.index];pre=Preprocessor().fit(pp,cc,pathways);x=pre.transform(pp,cc)['clinical'];stable=StableCox(10.).fit(x,cc);reference=CoxPHSurvivalAnalysis(alpha=10.,n_iter=500,tol=1e-10).fit(x,y(cc))
 np.testing.assert_allclose(stable.coef_,reference.coef_,atol=1e-5,rtol=1e-5);np.testing.assert_allclose(stable.probability(x),np.array([f(H) for f in reference.predict_survival_function(x)]),atol=1e-5,rtol=1e-5)
 (OUT/'solver_verification.json').write_text(json.dumps({'coefficient_max_error':float(np.max(abs(stable.coef_-reference.coef_))),'gradient':stable.gradient}),encoding='utf-8')
 for scope in (sys.argv[1:] or COHORTS+['Regroupe']):
  assert scope in COHORTS+['Regroupe']
  for fold in range(1,6):fit_fold(scope,fold,p,c,folds,pathways,manifest)

if __name__=='__main__':
 with threadpool_limits(limits=2):main()
