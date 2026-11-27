"""Exploratory full-cohort Schoenfeld diagnostics for clinical plus target proteins."""
from pathlib import Path
import numpy as np
import pandas as pd
import joblib
from scipy.stats import false_discovery_control
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test

OUT=Path(__file__).parent
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche\outputs')
data=joblib.load(ROOT/'12_commun_4_cohortes_20261112/results/common_prepared.joblib')
rows=[]
for label in ['BeatAML','CPTAC','CPTAC_alternatif','Allemagne','Chine']:
    p,c=data[label.split('_')[0]]
    frame=pd.DataFrame(dict(time=c.alternative_time if label.endswith('alternatif') else c.time,
                            event=c.event,age_10_ans=c.age/10,sexe_m=c.sex.eq('m').astype(float),
                            ELN_intermediaire=c.eln.eq('Intermediate').astype(float),
                            ELN_adverse=c.eln.eq('Adverse').astype(float)))
    for gene in ['BCL2','CD47']:
        frame[gene]=p[gene].groupby(c.platform).transform(lambda s:(s-s.mean())/s.std(ddof=0))
    frame=frame[c.eln.isin(['Favorable','Intermediate','Adverse']) & c.sex.isin(['m','f'])].dropna().copy()
    strata=None
    if label=='Allemagne':
        frame['plateforme']=c.loc[frame.index,'platform']
        strata='plateforme'
    fit=CoxPHFitter().fit(frame,'time','event',strata=strata)
    result=proportional_hazard_test(fit,frame,time_transform='rank').summary
    if label=='Chine':
        periods=[]
        early=frame.copy()
        early['event']=early.event & early.time.le(12)
        early['time']=early.time.clip(upper=12)
        late=frame.loc[frame.time.gt(12)].copy()
        late['time']=late.time-12
        for period,interval in [('0 à 12 mois',early),('après 12 mois',late)]:
            local=CoxPHFitter().fit(interval,'time','event')
            ci=np.exp(local.confidence_intervals_.loc['ELN_adverse'])
            periods.append(dict(periode=period,n=len(interval),deces=int(interval.event.sum()),
                                HR_adverse_favorable=local.hazard_ratios_['ELN_adverse'],
                                IC95_bas=ci.iloc[0],IC95_haut=ci.iloc[1]))
        pd.DataFrame(periods).to_csv(OUT/'chine_eln_periodes.csv',index=False)
    for var,row in result.iterrows():
        rows.append(dict(cohorte=label,variable=var,n=len(frame),deces=int(frame.event.sum()),p=row.p,
                         HR=fit.hazard_ratios_[var],IC95_bas=np.exp(fit.confidence_intervals_.loc[var].iloc[0]),
                         IC95_haut=np.exp(fit.confidence_intervals_.loc[var].iloc[1])))
results=pd.DataFrame(rows)
assert len(results)==30 and np.isfinite(results.p).all()
results['q_BH']=false_discovery_control(results.p)
results.to_csv(OUT/'diagnostic_PH.csv',index=False)
