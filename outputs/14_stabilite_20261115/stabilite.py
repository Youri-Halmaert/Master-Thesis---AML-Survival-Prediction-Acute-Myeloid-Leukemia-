"""Repeated paired evaluation of stage 13 panels. Run from the project or the staging folder."""
from pathlib import Path
import sys
import joblib
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
from sksurv.metrics import concordance_index_censored

OUT = Path(__file__).resolve().parent
ROOT = Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche\outputs')
sys.path.insert(0,str(ROOT/'13_panels_20261115'))
import analyse as previous
core = previous.core
N_REPEATS = 10

def standardize(raw, platforms, train, test):
    # Learn eligibility and imputation from training patients on each platform.
    z = np.empty_like(raw)
    keep = np.ones(raw.shape[1],bool)
    for platform in np.unique(platforms):
        ids = np.flatnonzero(platforms == platform)
        fit = np.intersect1d(train,ids)
        x = raw[fit]
        med = np.nanmedian(x,axis=0)
        filled = np.where(np.isnan(x),med,x)
        scale = filled.std(axis=0)
        keep &= (np.isfinite(x).mean(axis=0)>=.8) & (np.nanstd(x,axis=0)>1e-12)
        z[ids] = (np.where(np.isnan(raw[ids]),med,raw[ids])-filled.mean(axis=0))/np.where(scale>0,scale,1)
    assert np.isfinite(z[:,keep]).all()
    return z[train][:,keep],z[test][:,keep],keep

def subgroup_pairs(data,risk):
    rows = []
    for var in ['eln','sex','age_group']:
        for value,indices in data.groupby(var,dropna=False).indices.items():
            c = data.iloc[indices]
            con = dis = tied = 0
            if len(c)>1 and c.event.any():
                try:
                    _,con,dis,tied,_ = concordance_index_censored(c.event,c.time,risk[indices])
                except ValueError:
                    pass
            rows.append(dict(variable=var,groupe=value,n=len(c),deces=c.event.sum(),
                             credit=con+.5*tied,paires=con+dis+tied))
    return rows

def main():
    data = joblib.load(previous.COMMON/'common_prepared.joblib')
    scores, choices, groups, errors, splits = [],[],[],[],[]
    for label in ['BeatAML','CPTAC','CPTAC_alternatif','Allemagne','Chine']:
        cohort = label.split('_')[0]
        p,c = data[cohort]
        c = c.copy()
        if label.endswith('alternatif'): c['time']=c.alternative_time
        assert p.index.equals(c.index) and c.time.gt(0).all()
        raw=p.to_numpy(dtype=float)
        archived=pd.read_csv(previous.COMMON/('separe_'+cohort)/'predictions.csv')
        original=archived[archived.model.eq('clinical')].set_index('ID').fold.loc[c.index].to_numpy()
        for rep in range(N_REPEATS):
            cv=StratifiedKFold(5,shuffle=True,random_state=20261112+rep)
            partition=[(np.flatnonzero(original!=k),np.flatnonzero(original==k)) for k in range(1,6)] if rep==0 else list(cv.split(raw,c.platform+'_'+c.event.astype(str)))
            assert np.array_equal(np.sort(np.concatenate([b for _,b in partition])),np.arange(len(c)))
            for fold,(train,test) in enumerate(partition,1):
                assert not np.intersect1d(train,test).size
                info=dict(cohorte=label,repetition=rep+1,pli=fold)
                a,b=c.iloc[train],c.iloc[test]
                splits.extend(dict(**info,ID=i) for i in b.index)
                pre=core.Preprocessor()
                pre.age_median=a.age.median()
                scaler=StandardScaler().fit(pre.clinical(a))
                x,xt=scaler.transform(pre.clinical(a)),scaler.transform(pre.clinical(b))
                y,yt=core.outcomes(a),core.outcomes(b)
                fit=core.fit('clinical',{'alpha':10.},x,y)
                za,zb,keep=standardize(raw,c.platform.to_numpy(),train,test)
                genes=p.columns[keep]
                resid=a.event.to_numpy()-fit.cum_baseline_hazard_(a.time.to_numpy())*np.exp(fit.predict(x))
                best=np.argsort(-np.abs(za.T@resid),kind='stable')[:2]
                choices.extend(dict(**info,gene=g) for g in genes[best])
                for name,ids in [('Clinique',[]),('BCL2_CD47',genes.get_indexer(['BCL2','CD47'])),('Selection',best)]:
                    assert all(i>=0 for i in ids)
                    dx=np.column_stack([x,za[:,ids]]) if len(ids) else x
                    dt=np.column_stack([xt,zb[:,ids]]) if len(ids) else xt
                    model=core.fit('clinical',{'alpha':10.},dx,y) if len(ids) else fit
                    risk=model.predict(dt)
                    values,issues=core.metrics(y,yt,risk,core.predict_survival(model,dt))
                    scores.append(dict(**info,modele=name,**values))
                    errors.extend(dict(**info,modele=name,erreur=e) for e in issues)
                    groups.extend(dict(**info,modele=name,**r) for r in subgroup_pairs(b,risk))
        print(label,'terminé',flush=True)
    scores=pd.DataFrame(scores)
    old=pd.read_csv(ROOT/'13_panels_20261115'/'plis.csv')
    keys=['cohorte','pli','modele']
    metrics=['harrell','uno36','brier12','brier24']
    first=scores[scores.repetition==1].set_index(keys).sort_index()
    np.testing.assert_allclose(first[metrics],old.set_index(keys).sort_index()[metrics],atol=1e-10)
    repeats=scores.groupby(['cohorte','modele','repetition'])[metrics].agg(lambda s:s.mean() if s.count()==5 else np.nan).reset_index()
    paired=repeats.merge(repeats[repeats.modele=='Clinique'].drop(columns='modele'),on=['cohorte','repetition'],suffixes=('','_clin'))
    for m in metrics: paired['delta_'+m]=paired[m]-paired[m+'_clin']
    freq=pd.DataFrame(choices).groupby(['cohorte','gene']).size().rename('plis_sur_50').reset_index().sort_values(['cohorte','plis_sur_50'],ascending=[True,False])
    g=pd.DataFrame(groups).groupby(['cohorte','repetition','modele','variable','groupe'])[['n','deces','credit','paires']].sum().reset_index()
    g['harrell']=g.credit/g.paires.replace(0,np.nan)
    for file,frame in [('plis',scores),('repetitions',paired),('selections',pd.DataFrame(choices)),('frequences',freq),('sous_groupes',g),('partitions',pd.DataFrame(splits)),('erreurs',pd.DataFrame(errors,columns=['cohorte','repetition','pli','modele','erreur']))]:
        frame.to_csv(OUT/(file+'.csv'),index=False)
if __name__=='__main__':
    with threadpool_limits(limits=2):main()
