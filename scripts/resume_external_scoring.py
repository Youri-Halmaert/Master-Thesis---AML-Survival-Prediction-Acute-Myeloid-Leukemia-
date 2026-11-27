"""Resume reporting after index-name export failure, never refit/predict.

The original prediction and model locks remain byte-for-byte unchanged.
"""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import joblib
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from src.aml_imputed_validation import (directory,digest,stamp,csv,jsave,normalize_clinical,evaluate,
    survival_metrics,remission_metrics,cr1,CONFIG,KINDS)

def main():
    out=directory(ROOT)
    if (out/'external_receipt.json').exists():raise RuntimeError('Already completed')
    lock=json.loads((out/'model_lock.json').read_text(encoding='utf8'))
    receipt=json.loads((out/'prediction_lock.json').read_text(encoding='utf8'))
    assert lock['model_sha256']==digest(out/'final_models.joblib')==receipt['model_sha256']
    assert lock['code_sha256']==digest(ROOT/'src/aml_imputed_validation.py')
    assert receipt['survival_predictions_sha256']==digest(out/'survie_validation_predictions_sans_issues.csv')
    assert receipt['remission_predictions_sha256']==digest(out/'remission_validation_predictions_sans_issues.csv')
    bundle=joblib.load(out/'final_models.joblib')
    s=pd.read_csv(out/'survie_validation_predictions_sans_issues.csv',keep_default_na=False)
    r=pd.read_csv(out/'remission_validation_predictions_sans_issues.csv',keep_default_na=False)
    ids=s[s.model.eq('clinical')].ID.tolist()
    c=normalize_clinical(pd.read_excel(ROOT/'données allemandes/Data S3 Validation Cohort.xlsx',sheet_name='Clinical Characteristics')).loc[ids].rename_axis('ID')
    sm,rm=evaluate(bundle,c,s,r)
    # Verify already saved metrics before resuming additional summaries.
    for filename,values in [('survie_validation_metriques.csv',sm),('remission_validation_metriques.csv',rm)]:
        old=pd.read_csv(out/filename,keep_default_na=False).set_index('model');new=pd.DataFrame(values).set_index('model')
        assert np.allclose(old.to_numpy(float),new.loc[old.index,old.columns].to_numpy(float),atol=1e-12)
    csv(out/'clinique_validation_evaluation.csv',c.reset_index()[['ID','Sex','Age at Diagnosis [Years]','ELN2017','CR1','OS [months]','Death Event']])
    calibration=[]
    for kind in KINDS+['null']:
        sp=s[s.model.eq(kind)].set_index('ID').loc[c.index];rp=r[r.model.eq(kind)].set_index('ID').loc[c.index]
        for t in [12,24]:
            for group,positions in enumerate(np.array_split(np.argsort(sp[f'survival_{t}'].to_numpy(),kind='stable'),3),1):
                cc=c.iloc[positions];km=KaplanMeierFitter().fit(cc['OS [months]'],cc['Death Event'])
                calibration.append({'task':'survival','model':kind,'horizon':t,'group':group,'n':len(cc),
                    'predicted':float(sp.iloc[positions][f'survival_{t}'].mean()),'observed':float(km.predict(t)),
                    'n_at_risk':int(cc['OS [months]'].ge(t).sum())})
        for group,positions in enumerate(np.array_split(np.argsort(rp.probability_CR1.to_numpy(),kind='stable'),3),1):
            calibration.append({'task':'remission','model':kind,'horizon':None,'group':group,'n':len(positions),
                'predicted':float(rp.iloc[positions].probability_CR1.mean()),'observed':float(cr1(c.iloc[positions]).mean()),'n_at_risk':None})
    csv(out/'calibration_validation.csv',calibration)
    bootstrap=[];rng=np.random.default_rng(CONFIG['seed']+999);failures=[]
    bys={k:s[s.model.eq(k)].set_index('ID').loc[c.index] for k in KINDS}
    byr={k:r[r.model.eq(k)].set_index('ID').loc[c.index] for k in KINDS}
    for i in range(CONFIG['bootstrap_external']):
        draw=rng.integers(0,len(c),len(c));cb=c.iloc[draw]
        if np.unique(cr1(cb)).size<2:
            failures.append({'iteration':i,'error':'Only one remission class in resample; paired metrics omitted'})
            continue
        try:
            current=[]
            for k in KINDS:
                current.append({'iteration':i,'model':k,'task':'survival',**survival_metrics(bundle['y_train'],cb,bys[k].iloc[draw])})
                current.append({'iteration':i,'model':k,'task':'remission',**remission_metrics(cb,byr[k].iloc[draw])})
            bootstrap.extend(current)
        except (ValueError,ArithmeticError) as e:failures.append({'iteration':i,'error':str(e)})
    b=pd.DataFrame(bootstrap);csv(out/'bootstrap_validation.csv',b);jsave(out/'bootstrap_echecs.json',failures)
    intervals=[]
    for task,metrics in [('survival',['uno_cindex_36','brier_12','brier_24']),('remission',['auc','brier'])]:
        sub=b[b.task.eq(task)]
        for metric in metrics:
            wide=sub.pivot(index='iteration',columns='model',values=metric).dropna()
            for k in KINDS:
                vals=wide[k];intervals.append({'task':task,'metric':metric,'comparison':k,'n_bootstrap':len(vals),'low':float(vals.quantile(.025)),'high':float(vals.quantile(.975))})
            vals=wide['combined']-wide['clinical']
            intervals.append({'task':task,'metric':metric,'comparison':'combined_minus_clinical','n_bootstrap':len(vals),'low':float(vals.quantile(.025)),'high':float(vals.quantile(.975))})
    csv(out/'incertitude_validation.csv',intervals)
    receipt.update({'completed_utc':stamp(),'n':len(c),'deaths':int(c['Death Event'].sum()),'CR1':int(cr1(c).sum()),
        'n_at_risk_12':int(c['OS [months]'].ge(12).sum()),'n_at_risk_24':int(c['OS [months]'].ge(24).sum()),
        'n_censored_before_12':int((c['Death Event'].eq(0)&c['OS [months]'].lt(12)).sum()),
        'n_censored_before_24':int((c['Death Event'].eq(0)&c['OS [months]'].lt(24)).sum()),
        'recovery':'Scoring-only resume after ID index name lost during export. Frozen predictions loaded, not recomputed. Previously saved metrics matched to 1e-12.',
        'recovery_script_sha256':digest(Path(__file__))})
    jsave(out/'external_receipt.json',receipt)
    print('External scoring complete; frozen models/predictions unchanged; bootstrap failures:',len(failures),flush=True)

if __name__=='__main__':main()
