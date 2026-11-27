"""Paired pooled Cox comparison with a shared or study-specific baseline."""
from pathlib import Path
import sys
import joblib
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits

OUT=Path(__file__).resolve().parent
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche\outputs')
sys.path.insert(0,str(ROOT/'12_commun_4_cohortes_20261112'))
from run_common import CommonPreprocessor,core

def blocks(x,c,strata):
    groups=[]
    for group in np.unique(strata):
        ids=np.flatnonzero(strata==group)
        order=ids[np.argsort(-c.time.to_numpy()[ids],kind='stable')]
        times=c.time.to_numpy()[order]
        events=c.event.to_numpy()[order]
        event_times,counts=np.unique(times[events],return_counts=True)
        end=np.searchsorted(-times,-event_times,side='right')-1
        groups.append((group,x[order],events,event_times,counts,end))
    return groups

def fit_breslow(x,c,strata,alpha=10.):
    groups=blocks(x,c,strata)
    def objective(beta):
        loss=.5*alpha*np.dot(beta,beta)
        gradient=alpha*beta.copy()
        for _,design,events,_,counts,end in groups:
            eta=design@beta
            offset=eta.max()
            weight=np.exp(eta-offset)
            den=np.cumsum(weight)[end]
            num=np.cumsum(weight[:,None]*design,axis=0)[end]
            loss+=counts@(np.log(den)+offset)-eta[events].sum()
            gradient+=(counts/den)@num-design[events].sum(axis=0)
        return loss,gradient
    result=minimize(objective,np.zeros(x.shape[1]),method='L-BFGS-B',jac=True,
                    options=dict(ftol=1e-14,gtol=1e-7,maxiter=1000))
    if np.max(np.abs(result.jac))>=1e-3 or not np.isfinite(result.fun):
        from scipy.special import logsumexp
        def stable_objective(beta):
            loss=.5*alpha*np.dot(beta,beta)
            gradient=alpha*beta.copy()
            for _,design,events,_,counts,end in groups:
                eta=design@beta
                loss-=eta[events].sum()
                gradient-=design[events].sum(axis=0)
                for count,last in zip(counts,end):
                    norm=logsumexp(eta[:last+1])
                    loss+=count*norm
                    gradient+=count*(np.exp(eta[:last+1]-norm)@design[:last+1])
            return loss,gradient
        result=minimize(stable_objective,np.zeros(x.shape[1]),method='BFGS',jac=True,options=dict(gtol=1e-6,maxiter=1000))
    assert np.isfinite(result.fun) and np.max(np.abs(result.jac))<1e-3,(result.message,result.jac)
    baseline={}
    for group,design,_,times,counts,end in groups:
        eta=design@result.x
        log_den=np.log(np.cumsum(np.exp(eta-eta.max()))[end])+eta.max()
        baseline[group]=[np.exp(np.log(counts[times<=t])-log_den[times<=t]).sum() for t in [12,24]]
    return result.x,baseline

def main():
    common=ROOT/'12_commun_4_cohortes_20261112'/'results'
    data=joblib.load(common/'common_prepared.joblib')
    p=pd.concat([p for p,c in data.values()])
    c=pd.concat([c for p,c in data.values()]).loc[p.index]
    metrics=[]
    checks=[]
    recovery=[]
    for fold in range(1,6):
        frozen=joblib.load(common/'regroupe'/f'fold_{fold}.joblib')
        train,test=frozen['train_ids'],frozen['test_ids']
        assert set(train).isdisjoint(test)
        a,b=c.loc[train].copy(),c.loc[test].copy()
        pre=frozen['preprocessor']
        assert set(pre.training_ids)==set(train)
        z,_=pre.transform(p.loc[train],a)
        zt,_=pre.transform(p.loc[test],b)
        candidates=pd.DataFrame(frozen['tuning'])
        clinical=candidates[candidates.model.eq('clinical')].groupby('candidate').score.agg(['mean','count'])
        best=clinical[clinical['count'].eq(3)]['mean'].sort_values(ascending=False,kind='stable').index[0]
        alpha=core.grid('clinical')[int(best)]['alpha']
        beta,base=fit_breslow(z['clinical'],a,np.repeat('tous',len(a)),alpha=alpha)
        risk=zt['clinical']@beta
        prob=np.exp(-np.exp(risk[:,None])*np.array(base['tous']))
        archived=pd.DataFrame(frozen['predictions'])
        original=archived[archived.model.eq('clinical')].set_index('ID')
        if len(original):
            np.testing.assert_allclose(risk,original.loc[b.index,'risk'],atol=3e-4)
            np.testing.assert_allclose(prob,original.loc[b.index,['survival12','survival24']],atol=1e-4)
        for cohort in data:
            mask=b.cohort.eq(cohort)
            values,issues=core.metrics(core.outcomes(a[a.cohort.eq(cohort)]),core.outcomes(b[mask]),risk[mask],prob[mask])
            assert not issues
            recovery.append(dict(pli=fold,cohorte=cohort,alpha=alpha,reference_disponible=bool(len(original)),**values))
        for endpoint in ['principal','alternatif']:
            if endpoint=='alternatif':
                for subset in [a,b]:
                    mask=subset.cohort.eq('CPTAC')
                    subset.loc[mask,'time']=subset.loc[mask,'alternative_time']
            for name in ['Clinique','Clinique_PCA5']:
                x=z['clinical'] if name=='Clinique' else np.column_stack([z['clinical'],z['pca'][:,:5]])
                xt=zt['clinical'] if name=='Clinique' else np.column_stack([zt['clinical'],zt['pca'][:,:5]])
                for mode in ['commun','par_etude']:
                    strata=a.cohort.to_numpy() if mode=='par_etude' else np.repeat('tous',len(a))
                    beta,baseline=fit_breslow(x,a,strata)
                    if mode=='commun':
                        # Independent implementation, compare coefficients and absolute risk.
                        from sksurv.linear_model import CoxPHSurvivalAnalysis
                        ref=CoxPHSurvivalAnalysis(alpha=10.,ties='breslow').fit(x,core.outcomes(a))
                        np.testing.assert_allclose(x@beta,ref.predict(x),atol=2e-4,rtol=2e-4)
                        checks.append(dict(pli=fold,cible=endpoint,modele=name,max_ecart_score=np.max(abs(x@beta-ref.predict(x)))))
                    for cohort in data:
                        mask=b.cohort.eq(cohort)
                        risk=xt[mask]@beta
                        h=np.array(baseline[cohort if mode=='par_etude' else 'tous'])
                        prob=np.exp(-np.exp(risk[:,None])*h)
                        if mode=='commun':
                            np.testing.assert_allclose(prob,core.predict_survival(ref,xt[mask]),atol=1e-4)
                        values,issues=core.metrics(core.outcomes(a[a.cohort.eq(cohort)]),core.outcomes(b[mask]),risk,prob)
                        assert not issues and np.isfinite(list(values.values())).all()
                        metrics.append(dict(pli=fold,cible=endpoint,cohorte=cohort,modele=name,base=mode,**values))
    frame=pd.DataFrame(metrics)
    assert len(frame)==5*2*2*2*len(data)
    pd.DataFrame(recovery).to_csv(OUT/'clinique_regroupee_recalculee.csv',index=False)
    frame.to_csv(OUT/'base_plis.csv',index=False)
    frame.groupby(['cible','cohorte','modele','base'])[['uno36','harrell','brier12','brier24']].mean().to_csv(OUT/'base_moyennes.csv')
    pd.DataFrame(checks).to_csv(OUT/'base_verification.csv',index=False)
if __name__=='__main__':
    with threadpool_limits(limits=2):main()
