"""Reproducible nested validation of supplied Chinese proteomics; no German refit."""
from pathlib import Path
import sys, json, argparse
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import aml_imputed_validation as core
# China-only numerical budget. The German module/file and frozen results are unchanged.
# Reject nonconvergence rather than accepting a truncated estimate.
core.CONFIG = {**core.CONFIG, 'cox_max_iter': 10000}
import numpy as np
import pandas as pd
import joblib
from sklearn.model_selection import StratifiedKFold
from lifelines import KaplanMeierFitter
from sksurv.linear_model import CoxPHSurvivalAnalysis
from threadpoolctl import threadpool_limits

OUT = ROOT / 'outputs/05_chine_survie'
CONFIG = {
    'seed': 20261102, 'population': 'All 374 supplied patients, including APL, minors and all treatment groups',
    'primary_endpoint': 'OS', 'secondary_endpoint': 'EFS (not remission)',
    'status_coding': '1=event, 0=censored; conventional coding of supplied OS_status/EFS_status',
    'duration': 'Days confirmed by supervisor; months=days/30.4375',
    'features': 'All supplied protein groups; drop training-constant columns only',
    'transform': 'No additional log; StandardScaler fitted inside each training partition',
    'upstream_limit': 'Supplied whole-cohort batch correction/preprocessing cannot be repeated inside CV',
    'clinical': core.CONFIG['clinical'], 'outer_folds': 5, 'inner_folds': 3,
    'stratification': 'Event status, independently per endpoint',
    'cox': {k: core.CONFIG[k] for k in ['cox_l1_ratio','cox_fractions','cox_selection','cox_max_iter','cox_tol']},
    'clinical_ridge': 1e-4, 'combined_clinical_penalty': 0,
    'horizons_months': [12,24], 'uno_tau': 36, 'administrative_cap_metrics': 48,
    'external_validation': False, 'bootstrap': 500,
    'bootstrap_scope': 'Paired resampling within outer test folds, fixed OOF predictions; conditional uncertainty, not full training uncertainty',
    'calibration': 'Descriptive OOF probability tertiles, Kaplan-Meier estimate in each group',
    'numerical_revision': 'Initial 200000-iteration attempt archived incomplete; 10000-iteration budget chosen for numerical feasibility, not held-out performance. All folds rerun.',
}

def prepare():
    OUT.mkdir(parents=True, exist_ok=True)
    clinical_path=ROOT/'données chinoises/blood_bld-2024-027692-mmc2.xlsx'
    protein_path=ROOT/'données chinoises/Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv'
    raw=pd.read_excel(clinical_path, header=1).set_index('Sample_ID')
    raw.index.name='ID'
    d=pd.read_csv(protein_path)
    assert raw.index.is_unique and d['PG.ProteinGroups'].is_unique
    assert set(raw.index)==set(d.columns[2:])
    p=d.set_index('PG.ProteinGroups')[raw.index].T.astype(float)
    p.index.name='ID'
    assert np.isfinite(p.to_numpy()).all()
    assert raw.Sex.isin(['M','F']).all()
    assert raw.ELN_risk_2017.isin(['Favorable','Intermediate','Adverse']).all()
    for ep in ['OS','EFS']:
        assert raw[ep].gt(0).all() and raw[ep+'_status'].isin([0,1]).all()
    assert raw.Age.notna().all()
    protocol={'created_utc':core.stamp(), 'config':CONFIG,
              'inputs':{str(f.relative_to(ROOT)):core.digest(f) for f in [clinical_path,protein_path]},
              'code_sha256':core.digest(__file__), 'core_sha256':core.digest(ROOT/'src/aml_imputed_validation.py')}
    path=OUT/'protocol.json'
    if path.exists():
        old=json.loads(path.read_text(encoding='utf8'))
        assert all(old[k]==protocol[k] for k in ['config','inputs','code_sha256','core_sha256']), 'Protocol changed: do not reuse checkpoints'
    else: core.jsave(path,protocol)
    core.csv(OUT/'annotation_proteines.csv',d.iloc[:,:2])
    core.csv(OUT/'clinique_source.csv',raw.reset_index())
    audit=[]
    for col in p:
        s=p[col]
        audit.append({'protein':col,'mean':s.mean(),'sd':s.std(ddof=0),'min':s.min(),'max':s.max(),
                      'largest_exact_value_fraction':s.value_counts().iloc[0]/len(s)})
    core.csv(OUT/'audit_proteines.csv',audit)
    populations={'all':np.ones(len(raw),dtype=bool),'non_APL':~raw.WHO_classification_2022.eq('PML::RARA'),
                 'adult_non_APL_SOC':raw.Age.ge(18)&~raw.WHO_classification_2022.eq('PML::RARA')&raw.Induction_group.eq('SOC')}
    core.csv(OUT/'populations.csv',[{'population':name,'n':int(mask.sum()),'OS_events':int(raw.loc[mask,'OS_status'].sum()),
                                  'EFS_events':int(raw.loc[mask,'EFS_status'].sum())} for name,mask in populations.items()])
    return raw,p

def clinical(raw,endpoint):
    c=raw.rename(columns={'Age':'Age at Diagnosis [Years]','ELN_risk_2017':'ELN2017'}).copy()
    c['Sex']=c.Sex.str.lower();c['OS [months]']=c[endpoint]/30.4375;c['Death Event']=c[endpoint+'_status']
    return c

def tune(p,c,seed):
    y=core.outcomes(c); rows={k:[] for k in ['proteomic','combined']};notes=[];audit=[]
    for fold,(a,b) in enumerate(StratifiedKFold(3,shuffle=True,random_state=seed).split(p,y['event']),1):
        pre=core.Preprocessor().fit(p.iloc[a],c.iloc[a])
        ca,pa=pre.transform(p.iloc[a],c.iloc[a]);cb,pb=pre.transform(p.iloc[b],c.iloc[b])
        audit.append({'fold':fold,'train_ids':list(c.index[a]),'test_ids':list(c.index[b])})
        for kind in rows:
            xa=core.matrix(ca,pa,kind);xb=core.matrix(cb,pb,kind)
            try:
                model,fs=core.cox_path(xa,y[a],kind,notes,f'inner{fold}/{kind}')
                for j,f in enumerate(fs):
                    rows[kind].append({'fold':fold,'fraction':f,'score':core.uno(y[a],y[b],model.predict(xb,alpha=model.alphas_[j])),
                                      'proteins':int((abs(model.coef_[4 if kind=='combined' else 0:,j])>1e-8).sum())})
            except (ArithmeticError,ValueError,RuntimeError) as e:
                notes.append({'context':f'inner{fold}/{kind}','error':str(e)})
                for f in core.CONFIG['cox_fractions']:
                    try:
                        model,_=core.cox_path(xa,y[a],kind,notes,f'recovery{fold}/{kind}/{f}',fraction=f)
                        rows[kind].append({'fold':fold,'fraction':f,'score':core.uno(y[a],y[b],model.predict(xb)),
                                          'proteins':int((abs(model.coef_[4 if kind=='combined' else 0:,-1])>1e-8).sum())})
                    except (ArithmeticError,ValueError,RuntimeError) as err: notes.append({'context':f'recovery{fold}/{kind}/{f}','error':str(err)})
    # A failed scoring operation must not create duplicate successful fold/alpha records.
    for k in rows: rows[k]=pd.DataFrame(rows[k]).drop_duplicates(['fold','fraction'],keep='last').to_dict('records')
    return {k:core.select_survival(v) for k,v in rows.items()}, {'scores':rows,'warnings':notes,'splits':audit}

def fit(p,c,choices):
    pre=core.Preprocessor().fit(p,c);ca,pa=pre.transform(p,c);y=core.outcomes(c);models={};notes=[]
    for kind in core.KINDS:
        x=core.matrix(ca,pa,kind)
        if kind=='clinical':models[kind]=core.checked_fit(CoxPHSurvivalAnalysis(alpha=1e-4,n_iter=300,tol=1e-9),x,y,kind,notes)
        else:models[kind],_=core.cox_path(x,y,kind,notes,kind,baseline=True,fraction=choices[kind])
    km=KaplanMeierFitter().fit(y['time'],y['event'])
    return {'pre':pre,'models':models,'y_train':y,'km':np.array(km.predict([12,24])),'choices':choices,'warnings':notes}

def predict(bundle,p,c):
    ca,pa=bundle['pre'].transform(p,c);rows=[]
    for kind in core.KINDS+['null']:
        if kind=='null':risk=np.zeros(len(c));prob=np.tile(bundle['km'],(len(c),1))
        else:
            x=core.matrix(ca,pa,kind);model=bundle['models'][kind]
            risk=model.predict(x);prob=np.array([f([12,24]) for f in model.predict_survival_function(x)])
        assert np.isfinite(risk).all() and np.isfinite(prob).all()
        assert ((prob>=0)&(prob<=1)).all() and (prob[:,1]<=prob[:,0]+1e-12).all()
        rows.extend({'ID':id_,'model':kind,'risk':float(risk[i]),'survival_12':float(prob[i,0]),'survival_24':float(prob[i,1])} for i,id_ in enumerate(c.index))
    return pd.DataFrame(rows)

def coefficients(bundle):
    rows=[]
    for kind,model in bundle['models'].items():
        co=model.coef_ if kind=='clinical' else model.coef_[:,-1]
        names=core.CONFIG['clinical'] if kind=='clinical' else bundle['pre'].genes if kind=='proteomic' else core.CONFIG['clinical']+bundle['pre'].genes
        rows.extend({'model':kind,'feature':g,'coefficient':float(v)} for g,v in zip(names,co))
    return rows

def run_endpoint(raw,p,endpoint):
    out=OUT/endpoint;out.mkdir(exist_ok=True);c=clinical(raw,endpoint)
    ph=core.digest(OUT/'protocol.json');results=[]
    for fold,(a,b) in enumerate(StratifiedKFold(5,shuffle=True,random_state=CONFIG['seed']).split(p,c['Death Event']),1):
        path=out/f'fold_{fold}.joblib'
        if path.exists():
            result=joblib.load(path);assert result['protocol_hash']==ph
        else:
            print(endpoint,'fold',fold,'tuning',flush=True)
            choices,tuning=tune(p.iloc[a],c.iloc[a],CONFIG['seed']+fold)
            bundle=fit(p.iloc[a],c.iloc[a],choices);pred=predict(bundle,p.iloc[b],c.iloc[b]);metrics=[]
            for kind in core.KINDS+['null']:
                sp=pred[pred.model.eq(kind)].set_index('ID').loc[c.index[b]]
                metrics.append({'fold':fold,'model':kind,'n':len(b),'events':int(c.iloc[b]['Death Event'].sum()),**core.survival_metrics(bundle['y_train'],c.iloc[b],sp)})
            result={'protocol_hash':ph,'train_ids':list(c.index[a]),'test_ids':list(c.index[b]),'predictions':pred,
                    'metrics':metrics,'tuning':tuning,'bundle':bundle,'coefficients':coefficients(bundle)}
            joblib.dump(result,path)
        results.append(result);print(endpoint,'fold',fold,'saved',flush=True)
    core.csv(out/'metriques_partitions.csv',[m for r in results for m in r['metrics']])
    core.csv(out/'predictions_oof.csv',pd.concat([r['predictions'].assign(fold=i) for i,r in enumerate(results,1)]))
    core.csv(out/'coefficients_partitions.csv',[dict(fold=i,**v) for i,r in enumerate(results,1) for v in r['coefficients']])
    core.jsave(out/'audit_partitions.json',[{'fold':i,'train_ids':r['train_ids'],'test_ids':r['test_ids'],'inner':r['tuning']['splits'],'choices':r['bundle']['choices']} for i,r in enumerate(results,1)])
    for i,r in enumerate(results,1):core.jsave(out/f'tuning_fold_{i}.json',r['tuning'])
    final=out/'final_models.joblib'
    if not final.exists():
        print(endpoint,'final tuning',flush=True)
        choices,tuning=tune(p,c,CONFIG['seed']+100);bundle=fit(p,c,choices)
        joblib.dump(bundle,final);core.jsave(out/'tuning_final.json',tuning)
        core.csv(out/'coefficients_finaux.csv',coefficients(bundle))
        core.csv(out/'scaling_final.csv',{'protein':bundle['pre'].genes,'mean':bundle['pre'].ps.mean_,'sd':bundle['pre'].ps.scale_})
        core.jsave(out/'model_lock.json',{'created_utc':core.stamp(),'protocol_sha256':ph,'model_sha256':core.digest(final),'choices':choices,'n':len(c),'external_validated':False})
    print(endpoint,'COMPLETE',flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--endpoint',choices=['OS','EFS','all'],default='all');args=ap.parse_args()
    raw,p=prepare()
    with threadpool_limits(limits=2):
        for ep in (['OS','EFS'] if args.endpoint=='all' else [args.endpoint]):run_endpoint(raw,p,ep)

if __name__=='__main__':main()
