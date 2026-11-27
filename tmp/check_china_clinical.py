from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import run_china_validation as run
import joblib,numpy as np,pandas as pd
from sklearn.model_selection import StratifiedKFold
from sksurv.linear_model import CoxPHSurvivalAnalysis
from threadpoolctl import threadpool_limits
raw,p=joblib.load(run.OUT/'parallel_inputs.joblib')
rows=[]
with threadpool_limits(limits=2):
    for ep in ['OS','EFS']:
        c=run.clinical(raw,ep);y=run.core.outcomes(c)
        for fold,(a,b) in enumerate(StratifiedKFold(5,shuffle=True,random_state=run.CONFIG['seed']).split(p,y['event']),1):
            pre=run.core.Preprocessor().fit(p.iloc[a],c.iloc[a]);ca,_=pre.transform(p.iloc[a],c.iloc[a]);cb,_=pre.transform(p.iloc[b],c.iloc[b])
            model=CoxPHSurvivalAnalysis(alpha=1e-4,n_iter=300,tol=1e-9).fit(ca,y[a]);prob=np.array([f([12,24]) for f in model.predict_survival_function(cb)])
            pred=pd.DataFrame({'risk':model.predict(cb),'survival_12':prob[:,0],'survival_24':prob[:,1]},index=c.index[b])
            rows.append({'endpoint':ep,'fold':fold,**run.core.survival_metrics(y[a],c.iloc[b],pred)})
df=pd.DataFrame(rows);df.to_csv(ROOT/'tmp/china_clinical_check.csv',index=False)
print(df.groupby('endpoint')[['uno_cindex_36','brier_12','brier_24']].mean().round(4).to_string())
