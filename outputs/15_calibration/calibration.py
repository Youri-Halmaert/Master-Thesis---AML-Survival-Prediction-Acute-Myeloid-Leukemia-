"""Compare out-of-fold mean predicted survival with group Kaplan-Meier estimates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import joblib
from lifelines import KaplanMeierFitter
from threadpoolctl import threadpool_limits

OUT=Path(__file__).resolve().parent
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche\outputs')
prior=ROOT/'14_stabilite_20261115'
sys.path.insert(0,str(prior))
from risque_base import CommonPreprocessor,core,fit_breslow

def predictions():
    directory=ROOT/'12_commun_4_cohortes_20261112/results'
    data=joblib.load(directory/'common_prepared.joblib')
    proteins=pd.concat([p for p,c in data.values()])
    clinical=pd.concat([c for p,c in data.values()]).loc[proteins.index]
    archived=pd.read_csv(prior/'base_plis.csv').set_index(['pli','cible','cohorte','modele','base'])
    all_rows=[]
    for fold in range(1,6):
        saved=joblib.load(directory/'regroupe'/f'fold_{fold}.joblib')
        train,test=saved['train_ids'],saved['test_ids']
        proc=saved['preprocessor']
        assert set(train).isdisjoint(test) and set(train)==set(proc.training_ids)
        a,b=clinical.loc[train].copy(),clinical.loc[test].copy()
        z,_=proc.transform(proteins.loc[train],a)
        zt,_=proc.transform(proteins.loc[test],b)
        x=np.column_stack([z['clinical'],z['pca'][:,:5]])
        xt=np.column_stack([zt['clinical'],zt['pca'][:,:5]])
        for endpoint in ['principal','alternatif']:
            if endpoint=='alternatif':
                for frame in [a,b]:
                    mask=frame.cohort.eq('CPTAC')
                    frame.loc[mask,'time']=frame.loc[mask,'alternative_time']
            for mode in ['commun','par_etude']:
                strata=a.cohort.to_numpy() if mode=='par_etude' else np.repeat('tous',len(a))
                beta,baseline=fit_breslow(x,a,strata)
                for cohort in data:
                    mask=b.cohort.eq(cohort)
                    risk=xt[mask]@beta
                    hazard=baseline[cohort if mode=='par_etude' else 'tous']
                    probs=np.exp(-np.exp(risk[:,None])*hazard)
                    result,errors=core.metrics(core.outcomes(a[a.cohort.eq(cohort)]),core.outcomes(b[mask]),risk,probs)
                    assert not errors
                    for key,val in result.items():
                        np.testing.assert_allclose(val,archived.loc[(fold,endpoint,cohort,'Clinique_PCA5',mode),key],atol=1e-8)
                    rows=b.loc[mask,['cohort','time','event','eln','sex','age_group']].copy()
                    rows['ID']=rows.index
                    rows=rows.assign(pli=fold,cible=endpoint,base=mode,S12=probs[:,0],S24=probs[:,1])
                    all_rows.append(rows)
        print('pli',fold,flush=True)
    pred=pd.concat(all_rows,ignore_index=True)
    assert len(pred)==912*4 and not pred.duplicated(['ID','cible','base']).any()
    return pred

def summarize(pred):
    rows=[]
    for (endpoint,mode,cohort),co in pred.groupby(['cible','base','cohort']):
        for t in [12,24]:
            prob='S'+str(t)
            bins=pd.qcut(co[prob],3,labels=['basse','moyenne','haute'])
            sets=[('ensemble','Tous',co)]
            for var in ['eln','sex','age_group']:
                sets.extend((var,g,data) for g,data in co.groupby(var,dropna=False))
            sets.extend(('tiers_survie_predite',g,data) for g,data in co.groupby(bins,observed=True))
            for var,g,data in sets:
                n_risk=int(data.time.ge(t).sum())
                deaths=int((data.event & data.time.le(t)).sum())
                km=KaplanMeierFitter().fit(data.time,data.event)
                supported=n_risk>0 or km.survival_function_.iloc[-1,0]==0
                observed=km.predict(t) if supported else np.nan
                limits=km.confidence_interval_.loc[:t].iloc[-1] if supported else [np.nan,np.nan]
                predicted=data[prob].mean()
                rows.append(dict(cible=endpoint,base=mode,cohorte=cohort,mois=t,variable=var,groupe=g,n=len(data),
                                 deces_avant_ou_a_t=deaths,a_risque=n_risk,predite=predicted,observee=observed,
                                 IC95_obs_bas=float(np.asarray(limits)[0]),IC95_obs_haut=float(np.asarray(limits)[1]),
                                 ecart_points=100*(predicted-observed),fragile=len(data)<20 or n_risk<10))
    return pd.DataFrame(rows)
if __name__=='__main__':
    with threadpool_limits(limits=2):
        out=predictions()
    out.to_csv(OUT/'predictions.csv',index=False)
    summarize(out).to_csv(OUT/'calibration.csv',index=False)
