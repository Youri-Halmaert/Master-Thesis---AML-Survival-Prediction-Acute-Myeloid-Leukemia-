"""Three-study protein selection and adapted transfer to the fourth study."""
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from sksurv.metrics import concordance_index_censored
from threadpoolctl import threadpool_limits
from risque_base import ROOT,CommonPreprocessor,fit_breslow,blocks
from stabilite import subgroup_pairs
from report import pair_matrices
OUT=Path(__file__).parent

def main():
    folder=ROOT/'12_commun_4_cohortes_20261112/results'
    data=joblib.load(folder/'common_prepared.joblib')
    p=pd.concat([p for p,c in data.values()])
    c=pd.concat([c for p,c in data.values()]).loc[p.index]
    scores,choices,groups,uncertainty=[],[],[],[]
    for cohort in data:
        saved=joblib.load(folder/('transfert_'+cohort)/'fold_1.joblib')
        pre=saved['preprocessor']
        train,test=saved['train_ids'],saved['test_ids']
        a,b=c.loc[train].copy(),c.loc[test].copy()
        assert set(a.cohort).isdisjoint(b.cohort) and set(train)==set(pre.training_ids)
        z,_=pre.transform(p.loc[train],a)
        zt,audit=pre.transform(p.loc[test],b,adapt=True)
        assert sum(row['n_unlabeled_proteomes'] for row in audit)==len(b)
        for endpoint in ['principal','alternatif']:
            if endpoint=='alternatif':
                for frame in (a,b):
                    mask=frame.cohort.eq('CPTAC')
                    frame.loc[mask,'time']=frame.loc[mask,'alternative_time']
            strata=a.cohort.to_numpy()
            coef,_=fit_breslow(z['clinical'],a,strata)
            # Account for baseline differences before screening. Give each study equal weight.
            assoc=[]
            eta=z['clinical']@coef
            for study in sorted(a.cohort.unique()):
                ids=np.flatnonzero(strata==study)
                time=a.time.to_numpy()[ids]
                event=a.event.to_numpy()[ids]
                times,counts=np.unique(time[event],return_counts=True)
                hazard=np.cumsum([n*np.exp(-logsumexp(eta[ids][time>=t])) for n,t in zip(counts,times)])
                upto=np.searchsorted(times,time,side='right')
                resid=event-np.r_[0,hazard][upto]*np.exp(eta[ids])
                assoc.append(z['protein'][ids].T@resid/len(ids))
            best=np.argsort(-np.abs(np.mean(assoc,axis=0)),kind='stable')[:2]
            genes=pd.Index(pre.genes)
            choices.append(dict(cible=endpoint,etude=cohort,premiere=genes[best[0]],seconde=genes[best[1]]))
            weights=np.random.default_rng(20261115).multinomial(len(b),np.full(len(b),1/len(b)),size=1000).astype(float)
            for name,indices in [('Clinique',[]),('BCL2_CD47',genes.get_indexer(['BCL2','CD47'])),('Selection',best)]:
                assert all(i>=0 for i in indices)
                design=np.column_stack([z['clinical'],z['protein'][:,indices]]) if len(indices) else z['clinical']
                held=np.column_stack([zt['clinical'],zt['protein'][:,indices]]) if len(indices) else zt['clinical']
                beta=fit_breslow(design,a,strata)[0] if len(indices) else coef
                risk=held@beta
                score=concordance_index_censored(b.event,b.time,risk)[0]
                info=dict(cible=endpoint,etude=cohort,modele=name)
                num,den=pair_matrices(b.assign(risk=risk))
                assert np.isclose(num.sum()/den.sum(),score)
                if name=='Clinique':
                    clinical_num=num
                    bootstrap_den=((weights@den)*weights).sum(axis=1)
                else:
                    diff=num-clinical_num
                    samples=((weights@diff)*weights).sum(axis=1)/bootstrap_den
                    lo,hi=np.quantile(samples,[.025,.975])
                    uncertainty.append(dict(**info,delta=diff.sum()/den.sum(),IC95_bas=lo,IC95_haut=hi))
                scores.append(dict(**info,n=len(b),deces=b.event.sum(),harrell=score))
                groups.extend(dict(**info,**row) for row in subgroup_pairs(b,risk))
    frame=pd.DataFrame(scores)
    assert len(frame)==24
    frame.to_csv(OUT/'transfert.csv',index=False)
    ch=pd.DataFrame(choices)
    assert ch[ch.etude.eq('CPTAC')][['premiere','seconde']].drop_duplicates().shape[0]==1
    ch.to_csv(OUT/'transfert_choix.csv',index=False)
    pd.DataFrame(uncertainty).to_csv(OUT/'transfert_ecarts.csv',index=False)
    g=pd.DataFrame(groups)
    g['harrell']=g.credit/g.paires.replace(0,np.nan)
    g.to_csv(OUT/'transfert_sous_groupes.csv',index=False)
if __name__=='__main__':
    with threadpool_limits(limits=2):main()
