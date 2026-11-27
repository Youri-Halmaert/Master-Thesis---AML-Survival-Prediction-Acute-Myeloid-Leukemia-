from pathlib import Path
import sys,time,warnings
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
import run_china_validation as run
from sklearn.model_selection import StratifiedKFold
from sksurv.linear_model import CoxnetSurvivalAnalysis
from threadpoolctl import threadpool_limits
import numpy as np,joblib
raw,p=joblib.load(run.OUT/'parallel_inputs.joblib');c=run.clinical(raw,'OS')
a,b=list(StratifiedKFold(5,shuffle=True,random_state=run.CONFIG['seed']).split(p,c['Death Event']))[2]
p,c=p.iloc[a],c.iloc[a]
a,b=next(StratifiedKFold(3,shuffle=True,random_state=run.CONFIG['seed']+3).split(p,c['Death Event']))
p,c=p.iloc[a],c.iloc[a];pre=run.core.Preprocessor().fit(p,c);ca,pa=pre.transform(p,c);y=run.core.outcomes(c)
with threadpool_limits(limits=2):
    for kind in ['proteomic','combined']:
        x=run.core.matrix(ca,pa,kind);penalty=np.ones(x.shape[1]);penalty[:4 if kind=='combined' else 0]=0
        kw=dict(l1_ratio=.5,penalty_factor=penalty,tol=1e-6)
        start=time.monotonic()
        probe=CoxnetSurvivalAnalysis(n_alphas=2,alpha_min_ratio=.95,max_iter=10000,**kw).fit(x,y)
        print(kind,'probe seconds',time.monotonic()-start,flush=True)
        for limit in [1000,10000]:
            start=time.monotonic()
            with warnings.catch_warnings(record=True) as notes:
                try:
                    m=CoxnetSurvivalAnalysis(alphas=probe.alphas_[0]*np.array([1,.5,.2,.1,.05]),max_iter=limit,**kw).fit(x,y)
                    result=[str(w.message) for w in notes]
                except Exception as e:result=str(e)
            print(kind,limit,'seconds',time.monotonic()-start,'diagnostic',result,flush=True)
