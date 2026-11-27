from pathlib import Path
import json,joblib,numpy as np,pandas as pd
from sksurv.nonparametric import CensoringDistributionEstimator
from pooled_analysis import y,cap,COHORTS
P=Path(__file__).resolve().parent
c=joblib.load(P/'donnees_fusionnees.joblib')['clinical'];checks=0;worst=0.
for scope in COHORTS+['Regroupe']:
 for fold in range(1,6):
  r=joblib.load(P/scope/f'fold_{fold}.joblib');pred=r['predictions'];met=pd.DataFrame(r['metrics'])
  ca=c.loc[r['train_ids']]
  for cohort in pred.cohort.unique():
   km=CensoringDistributionEstimator().fit(cap(y(ca[ca.cohort.eq(cohort)])))
   for model,g in pred[pred.cohort.eq(cohort)].groupby('model'):
    times=g.time.to_numpy();events=g.event.to_numpy(dtype=bool)
    for h in [6,12,18,24]:
     s=g[f'survival_{h}'].to_numpy();cases=events&(times<=h);controls=times>h
     weights=1/km.predict_proba(times[cases]);gt=float(km.predict_proba(np.array([float(h)]))[0])
     brier=(np.sum(weights*s[cases]**2)+np.sum((1-s[controls])**2)/gt)/len(g)
     differences=(1-s[cases])[:,None]-(1-s[controls])[None,:]
     wins=np.where(np.abs(differences)<=1e-8,.5,(differences>0).astype(float))
     auc=float(np.sum(weights[:,None]*wins)/(weights.sum()*controls.sum()))
     row=met[met.cohort.eq(cohort)&met.model.eq(model)&met.horizon.eq(h)].iloc[0]
     np.testing.assert_allclose([brier,auc],[row.brier,row.auc],atol=1e-10,rtol=1e-10)
     worst=max(worst,abs(brier-row.brier),abs(auc-row.auc));checks+=1
result={'independent_brier_auc_rows':checks,'maximum_absolute_difference':worst,'passed':True}
(P/'verification_metrics.json').write_text(json.dumps(result,indent=2),encoding='utf8');print(result)
