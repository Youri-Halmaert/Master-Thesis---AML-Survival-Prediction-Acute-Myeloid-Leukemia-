"""Compare prespecified two-protein models on the archived outer test folds."""
from pathlib import Path
import sys
import joblib
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
from sksurv.metrics import concordance_index_censored

OUT = Path(__file__).resolve().parent
ROOT = Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche\outputs')
COMMON = ROOT / '12_commun_4_cohortes_20261112' / 'results'
sys.path.insert(0, str(ROOT / '11_analyse_nouveaux_20261112'))
import model as core

def protein_design(p, c, train, test):
    groups = c.platform.unique()
    eligible = pd.Series(True, index=p.columns)
    for group in groups:
        raw = p.loc[train.intersection(c.index[c.platform == group])]
        eligible &= raw.notna().mean().ge(.8) & raw.std(ddof=0).gt(1e-12)
    genes = p.columns[eligible]
    z = pd.DataFrame(index=c.index, columns=genes, dtype=float)
    for group in groups:
        ids = c.index[c.platform == group]
        a = p.loc[ids.intersection(train), genes]
        median = a.median()
        scaler = StandardScaler().fit(a.fillna(median))
        z.loc[ids] = scaler.transform(p.loc[ids, genes].fillna(median))
    return z.loc[train], z.loc[test]

def run():
    data = joblib.load(COMMON / 'common_prepared.joblib')
    scores, predictions, selected = [], [], []
    for label in ['BeatAML','CPTAC','CPTAC_alternatif','Allemagne','Chine']:
        cohort = label.split('_')[0]
        p, c = data[cohort]
        c = c.copy()
        if label.endswith('alternatif'):
            c['time'] = c.alternative_time
        assert c.time.gt(0).all() and p.index.equals(c.index)
        saved = pd.read_csv(COMMON / ('separe_'+cohort) / 'predictions.csv')
        folds = saved[saved.model.eq('clinical')].set_index('ID').fold.reindex(c.index)
        assert folds.notna().all() and folds.index.is_unique and folds.nunique()==5
        for fold in sorted(folds.unique()):
            train, test = c.index[folds != fold], c.index[folds == fold]
            a, b = c.loc[train], c.loc[test]
            proc = core.Preprocessor()
            proc.age_median = a.age.median()
            scale = StandardScaler().fit(proc.clinical(a))
            x, xt = scale.transform(proc.clinical(a)), scale.transform(proc.clinical(b))
            y, yt = core.outcomes(a), core.outcomes(b)
            clin = core.fit('clinical',{'alpha':10.},x,y)
            za, zb = protein_design(p,c,train,test)
            expected = clin.cum_baseline_hazard_(a.time.to_numpy()) * np.exp(clin.predict(x))
            residual = a.event.astype(float).to_numpy() - expected
            ranking = (za.T @ residual).abs().sort_values(ascending=False,kind='stable')
            learned = list(ranking.index[:2])
            selected.append(dict(cohorte=label,pli=fold,premiere=learned[0],seconde=learned[1]))
            for name, genes in [('Clinique',[]),('BCL2_CD47',['BCL2','CD47']),('Selection',learned)]:
                features = np.column_stack([x,za[genes]]) if genes else x
                held = np.column_stack([xt,zb[genes]]) if genes else xt
                fitted = core.fit('clinical',{'alpha':10.},features,y) if genes else clin
                risk = fitted.predict(held)
                prob = core.predict_survival(fitted,held)
                values, errors = core.metrics(y,yt,risk,prob)
                assert not errors and np.isfinite(list(values.values())).all()
                scores.append(dict(cohorte=label,pli=fold,modele=name,**values))
                for idx,r in zip(test,risk):
                    predictions.append(dict(cohorte=label,pli=fold,modele=name,ID=idx,score=r,
                                            **c.loc[idx,['time','event','eln','sex','age_group']].to_dict()))
    metrics = pd.DataFrame(scores)
    pp = pd.DataFrame(predictions)
    assert not pp.duplicated(['cohorte','modele','ID']).any()
    assert len(metrics)==75
    groups = []
    for variable in ['eln','sex','age_group']:
        for (label,name,value), subset in pp.groupby(['cohorte','modele',variable],dropna=False):
            concordant = comparable = 0
            for _, part in subset.groupby('pli'):
                if len(part)<2 or not part.event.any(): continue
                try: _, con, dis, tied, _ = concordance_index_censored(part.event,part.time,part.score)
                except ValueError: continue
                concordant += con + .5*tied
                comparable += con+dis+tied
            groups.append(dict(cohorte=label,modele=name,variable=variable,groupe=value,
                               n=len(subset),deces=subset.event.sum(),paires=comparable,
                               harrell=concordant/comparable if comparable else np.nan))
    for name, frame in [('plis',metrics),('moyennes',metrics.groupby(['cohorte','modele'],as_index=False)[['uno36','harrell','brier24']].mean()),('choix',pd.DataFrame(selected)),('predictions',pp),('sous_groupes',pd.DataFrame(groups))]:
        frame.to_csv(OUT/(name+'.csv'),index=False)
if __name__=='__main__':
    with threadpool_limits(limits=2): run()
