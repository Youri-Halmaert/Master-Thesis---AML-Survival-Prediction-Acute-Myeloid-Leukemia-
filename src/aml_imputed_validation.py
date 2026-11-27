"""Locked discovery-only development and outcome-blind external adaptation.

This module never reads external clinical outcomes during development. The
external phase first saves predictions and model hashes, then reads outcomes.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import warnings

import joblib
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss, log_loss, balanced_accuracy_score
from sklearn.exceptions import ConvergenceWarning
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.metrics import concordance_index_ipcw, concordance_index_censored, brier_score
from sksurv.util import Surv
from threadpoolctl import threadpool_limits

CONFIG = {
    'version': 1, 'seed': 20261031, 'outer_folds': 5, 'inner_folds': 3,
    'patients': 'All 177 discovery patients; published imputed log2 matrix',
    'features': 'Unique single gene symbol in each cohort AND shared canonical UniProt accession',
    'clinical': ['age', 'sex_male', 'ELN_Intermediate', 'ELN_Adverse'],
    'clinical_missing': 'Training mode for ELN; no test-outcome-dependent exclusions',
    'internal_scaling': 'StandardScaler ddof=0 fitted on training only; training-constant proteins removed',
    'external_scaling': 'One prespecified rule: target-cohort mean/SD per protein on all 75 unlabeled proteomes; clinical scaling stays discovery-fitted',
    'external_status': 'Transductive cohort adaptation, not single-patient deployment; no recalibration on external outcomes',
    'survival': 'OS months + Death Event; Cox clinical (fixed ridge 1e-4), Cox elastic net protein/combined',
    'cox_l1_ratio': 0.5, 'cox_fractions': [1., .5, .2, .1, .05],
    'cox_selection': 'All 3 inner folds valid; sparsest within 0.01 of best mean Uno C36; then strongest penalty',
    'cox_max_iter': 200000, 'cox_tol': 1e-6,
    'combined_cox_clinical_penalty': 0.,
    'remission': 'Recorded CR1 vs no CR1; article definition 45 days after last induction cycle, allowing residual cytopenias; not a fixed interval from diagnosis',
    'logistic_C': [.001, .01, .1, 1., 10.],
    'logistic_selection': 'All 3 inner folds valid; strongest L2 penalty within 0.005 of minimum mean Brier',
    'logistic_penalty': 'L2 on all predictors, including clinical predictors in combined model; intercept unpenalized',
    'classification_threshold': .5, 'horizons_months': [12., 24.],
    'uno_tau': 36., 'administrative_cap_metrics': 48.,
    'bootstrap_external': 500,
    'external_bootstrap_scope': 'Paired patient resampling of frozen predictions; conditional on fitted models and target scaling',
    'sources_limit': 'Published whole-cohort imputation cannot be replayed within CV; external ELN version retained as supplied',
}
KINDS = ['clinical', 'proteomic', 'combined']
ANN = ['PG.ProteinAccessions','PG.Genes','PG.UniProtIds','PG.ProteinNames']

def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def stamp(): return datetime.now(timezone.utc).isoformat()
def jsave(path,obj): Path(path).write_text(json.dumps(obj,indent=2,ensure_ascii=False,default=str,allow_nan=False),encoding='utf8')
def csv(path,rows): pd.DataFrame(rows).to_csv(path,index=False,encoding='utf-8-sig')
def directory(root): return Path(root)/'outputs/04_impute_sexe_remission_validation'

def normalize_clinical(frame):
    c=frame.dropna(axis=1,how='all').copy(); c.columns=c.columns.str.strip()
    c=c.rename(columns={'ELN':'ELN2017'}).set_index('ID')
    assert c.index.is_unique and c.index.notna().all()
    for col in ['Age at Diagnosis [Years]','OS [months]','Death Event']:
        c[col]=pd.to_numeric(c[col],errors='raise')
        assert np.isfinite(c[col]).all(), col
    assert c['OS [months]'].gt(0).all()
    assert c['Death Event'].isin([0,1]).all()
    assert c.Sex.isin(['f','m']).all()
    assert c.ELN2017.dropna().isin(['Favorable','Intermediate','Adverse']).all()
    assert c.CR1.isin(['CR1','no CR1']).all()
    return c

def canonical_accessions(value):
    import re
    return {re.sub(r'-\d+$','',a.strip()) for a in str(value).split(';') if a.strip()}

def gene_rows(frame,gene_column):
    genes=frame[gene_column].fillna('').astype(str).str.strip()
    valid=genes.str.fullmatch(r'[A-Za-z0-9_-]+') & ~genes.duplicated(keep=False)
    return {g:i for i,g in genes[valid].items()}

def prepare(root):
    root=Path(root); out=directory(root); out.mkdir(parents=True,exist_ok=True)
    workbook=root/'données allemandes/données scalées/Allemagne_decouverte_proteome_standardise.xlsx'
    validation=root/'données allemandes/Data S3 Validation Cohort.xlsx'
    d=pd.read_excel(workbook,sheet_name='Proteome impute log2')
    c=normalize_clinical(pd.read_excel(workbook,sheet_name='Clinique'))
    # Read only proteomic sheet, never the external clinical sheet here.
    v=pd.read_excel(validation,sheet_name='Imputed Proteome',dtype=object)
    vids=v.iloc[0,:75].astype(str).tolist()
    assert len(set(vids))==75 and all(x.startswith('AML') for x in vids)
    v=v.iloc[1:].reset_index(drop=True)
    dr=gene_rows(d,'PG.Genes'); vr=gene_rows(v,'Gene names')
    mapping=[]
    for gene in sorted(set(dr)&set(vr)):
        i,j=dr[gene],vr[gene]
        shared=canonical_accessions(d.loc[i,'PG.ProteinAccessions']) & canonical_accessions(v.loc[j,'Protein IDs'])
        if shared:
            mapping.append({'gene':gene,'discovery_row':int(i),'validation_row':int(j),
                            'discovery_accessions':d.loc[i,'PG.ProteinAccessions'],
                            'validation_accessions':v.loc[j,'Protein IDs'],
                            'shared_canonical_accessions':';'.join(sorted(shared))})
    m=pd.DataFrame(mapping); genes=m.gene.tolist()
    p=d.loc[m.discovery_row,c.index].apply(pd.to_numeric,errors='raise').T
    p.columns=genes
    pv=v.iloc[m.validation_row,:75].apply(pd.to_numeric,errors='raise').T
    pv.index=vids;pv.columns=genes
    assert p.shape[0]==177 and pv.shape[0]==75 and len(genes)>3000
    assert np.isfinite(p.to_numpy()).all() and np.isfinite(pv.to_numpy()).all()
    csv(out/'correspondance_proteines.csv',mapping)
    inputs={'discovery_workbook':digest(workbook),'external_workbook':digest(validation)}
    protocol={'created_utc':stamp(),'config':CONFIG,'inputs':inputs,'n_common_genes':len(genes),
              'mapping_sha256':digest(out/'correspondance_proteines.csv'),
              'clinical_discovery_n':len(c),'CR1_discovery':c.CR1.value_counts().to_dict(),
              'deaths_discovery':int(c['Death Event'].sum()),
              'external_clinical_read_during_prepare':False,
              'versions':{x:importlib.metadata.version(x) for x in ['numpy','pandas','scikit-learn','scikit-survival','lifelines']}}
    if (out/'protocol.json').exists():
        old=json.loads((out/'protocol.json').read_text(encoding='utf8'))
        if old['config']!=CONFIG or old['inputs']!=inputs or old['mapping_sha256']!=protocol['mapping_sha256']:
            raise RuntimeError('Existing protocol differs; do not overwrite a locked external experiment')
    else:jsave(out/'protocol.json',protocol)
    joblib.dump({'proteins':p,'clinical':c,'target_proteins':pv},out/'prepared.joblib')
    print(f'Prepared {len(c)} discovery patients, {len(pv)} target proteomes, {len(genes)} common genes',flush=True)
    return out

def outcomes(c): return Surv.from_arrays(c['Death Event'].astype(bool),c['OS [months]'].astype(float))
def cr1(c): return c.CR1.eq('CR1').astype(int).to_numpy()
def censored(y):
    y=y.copy(); y['event'] &= y['time']<=CONFIG['administrative_cap_metrics']
    y['time']=np.minimum(y['time'],CONFIG['administrative_cap_metrics']); return y
def uno(ya,yb,risk): return float(concordance_index_ipcw(censored(ya),censored(yb),risk,tau=CONFIG['uno_tau'])[0])

class Preprocessor:
    def clinical_array(self,c):
        e=c.ELN2017.fillna(self.eln_mode)
        return np.column_stack([c['Age at Diagnosis [Years]'].to_numpy()/10.,c.Sex.eq('m'),e.eq('Intermediate'),e.eq('Adverse')]).astype(float)
    def fit(self,p,c):
        if not p.index.equals(c.index):raise ValueError('Patient order mismatch')
        self.training_ids=list(c.index);self.eln_mode=c.ELN2017.mode().iloc[0]
        self.genes=list(p.columns[p.std(ddof=0).gt(1e-12)])
        if not self.genes:raise ValueError('No variable proteins')
        self.ps=StandardScaler().fit(p[self.genes]);self.cs=StandardScaler().fit(self.clinical_array(c))
        return self
    def transform(self,p,c):
        if not p.index.equals(c.index):raise ValueError('Patient order mismatch')
        return self.cs.transform(self.clinical_array(c)),self.ps.transform(p[self.genes])
    def target_proteins(self,p):
        # Frozen outcome-blind adaptation: no comparison with alternative transforms.
        target_scaler=StandardScaler().fit(p[self.genes])
        return target_scaler.transform(p[self.genes]),target_scaler

def matrix(c,p,kind):
    if kind=='clinical':return c
    if kind=='proteomic':return p
    return np.column_stack([c,p])

def checked_fit(model,x,y,context,notes):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always'); model.fit(x,y)
    for w in caught:
        notes.append({'context':context,'category':w.category.__name__,'message':str(w.message)})
    if any(issubclass(w.category,(ConvergenceWarning,RuntimeWarning)) for w in caught):
        raise RuntimeError('Numerical warning: '+context)
    return model

def cox_path(x,y,kind,notes,context,baseline=False,fraction=None):
    penalty=np.ones(x.shape[1]); nclinical=4 if kind=='combined' else 0
    penalty[:nclinical]=0
    kwargs=dict(l1_ratio=CONFIG['cox_l1_ratio'],penalty_factor=penalty,tol=CONFIG['cox_tol'],max_iter=CONFIG['cox_max_iter'])
    probe=checked_fit(CoxnetSurvivalAnalysis(n_alphas=2,alpha_min_ratio=.95,**kwargs),x,y,context+'/probe',notes)
    amax=float(probe.alphas_[0]); assert np.isfinite(amax) and amax>0
    fractions=[f for f in CONFIG['cox_fractions'] if fraction is None or f>=fraction]
    model=checked_fit(CoxnetSurvivalAnalysis(alphas=amax*np.array(fractions),fit_baseline_model=baseline,**kwargs),x,y,context,notes)
    assert len(model.alphas_)==len(fractions) and np.isfinite(model.coef_).all()
    return model, fractions

def logistic(C):return LogisticRegression(C=C,l1_ratio=0.,solver='lbfgs',max_iter=3000,tol=1e-7,random_state=CONFIG['seed'])

def select_survival(rows):
    g=pd.DataFrame(rows).groupby('fraction').agg(score=('score','mean'),n=('score','count'),proteins=('proteins','mean')).reset_index()
    g=g[g.n.eq(CONFIG['inner_folds'])]
    if g.empty:raise RuntimeError('No valid Cox setting in every inner fold')
    near=g[g.score>=g.score.max()-.01]
    return float(near.sort_values(['proteins','fraction'],ascending=[True,False]).iloc[0]['fraction'])

def select_remission(rows):
    g=pd.DataFrame(rows).groupby('C').agg(score=('score','mean'),n=('score','count')).reset_index()
    g=g[g.n.eq(CONFIG['inner_folds'])]
    if g.empty:raise RuntimeError('No valid logistic setting in every inner fold')
    return float(g[g.score<=g.score.min()+.005].sort_values('C').iloc[0]['C'])

def tune(p,c,seed,context):
    y=outcomes(c); r=cr1(c); strata=c['Death Event'].astype(int).astype(str)+'_'+pd.Series(r,index=c.index).astype(str)
    assert strata.value_counts().min()>=CONFIG['inner_folds']
    splits=StratifiedKFold(CONFIG['inner_folds'],shuffle=True,random_state=seed)
    srows={k:[] for k in ['proteomic','combined']};rrows={k:[] for k in KINDS};notes=[];audit=[]
    for fold,(a,b) in enumerate(splits.split(p,strata),1):
        pre=Preprocessor().fit(p.iloc[a],c.iloc[a]);ca,pa=pre.transform(p.iloc[a],c.iloc[a]);cb,pb=pre.transform(p.iloc[b],c.iloc[b])
        audit.append({'fold':fold,'train_ids':list(c.index[a]),'test_ids':list(c.index[b])})
        for kind in KINDS:
            xa=matrix(ca,pa,kind);xb=matrix(cb,pb,kind)
            if kind!='clinical':
                try:
                    model,fractions=cox_path(xa,y[a],kind,notes,f'{context}/inner{fold}/{kind}')
                    for j,f in enumerate(fractions):
                        srows[kind].append({'fold':fold,'fraction':f,'score':uno(y[a],y[b],model.predict(xb,alpha=model.alphas_[j])),
                                           'proteins':int((abs(model.coef_[4 if kind=='combined' else 0:,j])>1e-8).sum())})
                except (ArithmeticError,ValueError,RuntimeError) as e:
                    notes.append({'context':f'{context}/inner{fold}/{kind}','category':'path_failure','message':str(e)})
                    # Predeclared numerical recovery: warm prefixes, training data only.
                    for f in CONFIG['cox_fractions']:
                        try:
                            model,_=cox_path(xa,y[a],kind,notes,f'{context}/recover/{f}',fraction=f)
                            srows[kind].append({'fold':fold,'fraction':f,'score':uno(y[a],y[b],model.predict(xb)),
                                               'proteins':int((abs(model.coef_[4 if kind=='combined' else 0:,-1])>1e-8).sum())})
                        except (ArithmeticError,ValueError,RuntimeError) as error:
                            notes.append({'context':f'{context}/recover/{f}','category':'failed','message':str(error)})
            for C in CONFIG['logistic_C']:
                try:
                    model=checked_fit(logistic(C),xa,r[a],f'{context}/inner{fold}/{kind}/logistic/{C}',notes)
                    probability=model.predict_proba(xb)[:,1]
                    rrows[kind].append({'fold':fold,'C':C,'score':float(brier_score_loss(r[b],probability))})
                except (ArithmeticError,ValueError,RuntimeError) as e:
                    notes.append({'context':f'{context}/logistic/{C}','category':'failed','message':str(e)})
    choices={'survival':{k:select_survival(v) for k,v in srows.items()},'remission':{k:select_remission(v) for k,v in rrows.items()}}
    return choices,{'survival':srows,'remission':rrows,'warnings':notes,'splits':audit}

def fit_models(p,c,choices,context):
    pre=Preprocessor().fit(p,c);ca,pa=pre.transform(p,c);y=outcomes(c);r=cr1(c);notes=[]
    survival={};remission={}
    for kind in KINDS:
        x=matrix(ca,pa,kind)
        if kind=='clinical':
            survival[kind]=checked_fit(CoxPHSurvivalAnalysis(alpha=1e-4,n_iter=300,tol=1e-9),x,y,context+'/clinical_cox',notes)
        else:
            survival[kind],_=cox_path(x,y,kind,notes,context+'/'+kind,baseline=True,fraction=choices['survival'][kind])
        remission[kind]=checked_fit(logistic(choices['remission'][kind]),x,r,context+'/'+kind+'/logistic',notes)
    km=KaplanMeierFitter().fit(y['time'],y['event'])
    return {'pre':pre,'survival':survival,'remission':remission,'y_train':y,'CR1_prevalence':float(r.mean()),
            'km':np.array(km.predict(CONFIG['horizons_months'])),'choices':choices,'notes':notes}

def predict(bundle,cp,pp,ids):
    s=[];r=[]
    for kind in KINDS:
        x=matrix(cp,pp,kind);model=bundle['survival'][kind]
        risk=model.predict(x);prob=np.array([f(CONFIG['horizons_months']) for f in model.predict_survival_function(x)])
        rp=bundle['remission'][kind].predict_proba(x)[:,1]
        assert np.isfinite(risk).all() and np.isfinite(prob).all() and np.isfinite(rp).all()
        assert ((prob>=0)&(prob<=1)).all() and (prob[:,1]<=prob[:,0]+1e-12).all()
        for i,id_ in enumerate(ids):
            s.append({'ID':id_,'model':kind,'risk':float(risk[i]),'survival_12':float(prob[i,0]),'survival_24':float(prob[i,1])})
            r.append({'ID':id_,'model':kind,'probability_CR1':float(rp[i]),'predicted_CR1':int(rp[i]>=.5)})
    for id_ in ids:
        s.append({'ID':id_,'model':'null','risk':0.,'survival_12':float(bundle['km'][0]),'survival_24':float(bundle['km'][1])})
        r.append({'ID':id_,'model':'null','probability_CR1':bundle['CR1_prevalence'],'predicted_CR1':int(bundle['CR1_prevalence']>=.5)})
    return pd.DataFrame(s),pd.DataFrame(r)

def survival_metrics(train,c,preds):
    y=outcomes(c);risk=preds.risk.to_numpy();prob=preds[['survival_12','survival_24']].to_numpy()
    scores=brier_score(censored(train),censored(y),prob,CONFIG['horizons_months'])[1]
    return {'uno_cindex_36':uno(train,y,risk),'harrell_cindex':float(concordance_index_censored(y['event'],y['time'],risk)[0]),
            'brier_12':float(scores[0]),'brier_24':float(scores[1])}

def remission_metrics(c,preds):
    y=cr1(c);prob=preds.probability_CR1.to_numpy();label=prob>=.5
    return {'auc':float(roc_auc_score(y,prob)),'average_precision':float(average_precision_score(y,prob)),
            'brier':float(brier_score_loss(y,prob)),'log_loss':float(log_loss(y,prob,labels=[0,1])),
            'balanced_accuracy':float(balanced_accuracy_score(y,label)),
            'sensitivity_CR1':float(label[y==1].mean()),'specificity_no_CR1':float((~label[y==0]).mean())}

def evaluate(bundle,c,s,r):
    sm=[];rm=[]
    for kind in KINDS+['null']:
        sp=s[s.model.eq(kind)].set_index('ID').loc[c.index];rp=r[r.model.eq(kind)].set_index('ID').loc[c.index]
        sm.append({'model':kind,'n':len(c),'events':int(c['Death Event'].sum()),**survival_metrics(bundle['y_train'],c,sp)})
        rm.append({'model':kind,'n':len(c),'CR1':int(cr1(c).sum()),**remission_metrics(c,rp)})
    return sm,rm

def internal(root):
    out=directory(root);d=joblib.load(out/'prepared.joblib');p,c=d['proteins'],d['clinical']
    protocol_hash=digest(out/'protocol.json');code_hash=digest(Path(__file__))
    strata=c['Death Event'].astype(int).astype(str)+'_'+c.CR1
    assert strata.value_counts().min()>=CONFIG['outer_folds']
    allsm=[];allrm=[];alls=[];allr=[];audit=[]
    for fold,(a,b) in enumerate(StratifiedKFold(CONFIG['outer_folds'],shuffle=True,random_state=CONFIG['seed']).split(p,strata),1):
        checkpoint=out/f'fold_{fold}.joblib'
        if checkpoint.exists():
            result=joblib.load(checkpoint)
            if result['protocol_hash']!=protocol_hash or result['code_hash']!=code_hash:raise RuntimeError('Stale checkpoint')
        else:
            print('Internal fold',fold,'tuning',flush=True)
            choices,tuning=tune(p.iloc[a],c.iloc[a],CONFIG['seed']+fold,f'outer{fold}')
            bundle=fit_models(p.iloc[a],c.iloc[a],choices,f'outer{fold}/fit')
            cp,pp=bundle['pre'].transform(p.iloc[b],c.iloc[b]);s,r=predict(bundle,cp,pp,c.index[b]);sm,rm=evaluate(bundle,c.iloc[b],s,r)
            result={'protocol_hash':protocol_hash,'code_hash':code_hash,'survival_metrics':sm,'remission_metrics':rm,
                    'survival_predictions':s,'remission_predictions':r,'tuning':tuning,'notes':bundle['notes'],
                    'choices':choices,'train_ids':list(c.index[a]),'test_ids':list(c.index[b])}
            joblib.dump(result,checkpoint)
        allsm.extend([{'fold':fold,**x} for x in result['survival_metrics']]);allrm.extend([{'fold':fold,**x} for x in result['remission_metrics']])
        alls.append(result['survival_predictions'].assign(fold=fold));allr.append(result['remission_predictions'].assign(fold=fold))
        audit.append({'fold':fold,'train_ids':result['train_ids'],'test_ids':result['test_ids'],'inner':result['tuning']['splits'],'choices':result['choices']})
        jsave(out/f'tuning_fold_{fold}.json',result['tuning'])
        print('Internal fold',fold,'saved',flush=True)
    csv(out/'survie_interne_partitions.csv',allsm);csv(out/'remission_interne_partitions.csv',allrm)
    csv(out/'survie_interne_predictions.csv',pd.concat(alls));csv(out/'remission_interne_predictions.csv',pd.concat(allr));jsave(out/'audit_partitions.json',audit)
    print('Final discovery tuning',flush=True)
    finalpath=out/'final_models.joblib'
    if finalpath.exists():raise RuntimeError('Final models already exist; do not refit after external evaluation')
    choices,tuning=tune(p,c,CONFIG['seed']+100,'final')
    bundle=fit_models(p,c,choices,'final/fit');joblib.dump(bundle,finalpath)
    jsave(out/'tuning_final.json',tuning)
    lock={'locked_utc':stamp(),'protocol_sha256':protocol_hash,'code_sha256':code_hash,'model_sha256':digest(finalpath),
          'choices':choices,'n_train':len(c),'n_proteins':len(bundle['pre'].genes),'external_outcomes_accessed':False,
          'warnings_final_fit':bundle['notes']}
    jsave(out/'model_lock.json',lock)
    csv(out/'scaling_decouverte.csv',{'gene':bundle['pre'].genes,'mean_log2':bundle['pre'].ps.mean_,'sd_log2':bundle['pre'].ps.scale_})
    coefficients=[]
    for task in ['survival','remission']:
        for kind in KINDS:
            model=bundle[task][kind];co=np.asarray(model.coef_)
            if task=='survival' and kind!='clinical':co=co[:,-1]
            co=co.ravel()
            names=CONFIG['clinical'] if kind=='clinical' else bundle['pre'].genes if kind=='proteomic' else CONFIG['clinical']+bundle['pre'].genes
            coefficients.extend([{'task':task,'model':kind,'feature':g,'coefficient':float(v)} for g,v in zip(names,co)])
    csv(out/'coefficients_finaux.csv',coefficients)
    print('Final models LOCKED',lock['model_sha256'],flush=True)

def external(root):
    root=Path(root);out=directory(root)
    if (out/'external_receipt.json').exists():raise RuntimeError('External evaluation already saved; no automatic rerun')
    lock=json.loads((out/'model_lock.json').read_text(encoding='utf8'))
    assert lock['protocol_sha256']==digest(out/'protocol.json')
    assert lock['code_sha256']==digest(Path(__file__))
    assert lock['model_sha256']==digest(out/'final_models.joblib')
    d=joblib.load(out/'prepared.joblib');bundle=joblib.load(out/'final_models.joblib');pv=d['target_proteins']
    pp,target_scaler=bundle['pre'].target_proteins(pv)
    csv(out/'scaling_validation_sans_issues.csv',{'gene':bundle['pre'].genes,'mean_log2_ratio':target_scaler.mean_,'sd_log2_ratio':target_scaler.scale_,
                                               'constant_in_target':target_scaler.var_<=1e-24})
    path=root/'données allemandes/Data S3 Validation Cohort.xlsx'
    # Only baseline covariates are requested before predictions are frozen.
    baseline=pd.read_excel(path,sheet_name='Clinical Characteristics',usecols=lambda x:str(x).strip() in ['ID','Sex','Age at Diagnosis [Years]','ELN'])
    baseline.columns=baseline.columns.str.strip();baseline=baseline.rename(columns={'ELN':'ELN2017'}).set_index('ID').loc[pv.index]
    assert baseline.Sex.isin(['m','f']).all() and baseline['Age at Diagnosis [Years]'].notna().all()
    cp=bundle['pre'].cs.transform(bundle['pre'].clinical_array(baseline))
    s,r=predict(bundle,cp,pp,pv.index)
    csv(out/'survie_validation_predictions_sans_issues.csv',s);csv(out/'remission_validation_predictions_sans_issues.csv',r)
    receipt={'predictions_frozen_utc':stamp(),'model_sha256':digest(out/'final_models.joblib'),
             'survival_predictions_sha256':digest(out/'survie_validation_predictions_sans_issues.csv'),
             'remission_predictions_sha256':digest(out/'remission_validation_predictions_sans_issues.csv'),
             'external_ELN_missing':int(baseline.ELN2017.isna().sum()),'ELN_fill_from_discovery':bundle['pre'].eln_mode,
             'target_constant_proteins':int((target_scaler.var_<=1e-24).sum()),'outcomes_read_after_prediction_freeze':True}
    jsave(out/'prediction_lock.json',receipt)
    # First external outcome read in this pipeline is BELOW the immutable predictions.
    c=normalize_clinical(pd.read_excel(path,sheet_name='Clinical Characteristics')).loc[pv.index]
    sm,rm=evaluate(bundle,c,s,r)
    csv(out/'survie_validation_metriques.csv',sm);csv(out/'remission_validation_metriques.csv',rm)
    csv(out/'clinique_validation_evaluation.csv',c.reset_index()[['ID','Sex','Age at Diagnosis [Years]','ELN2017','CR1','OS [months]','Death Event']])
    calibration=[]
    for kind in KINDS+['null']:
        sp=s[s.model.eq(kind)].set_index('ID').loc[c.index];rp=r[r.model.eq(kind)].set_index('ID').loc[c.index]
        for t in [12,24]:
            # Ties broken by position, outcome-blind; descriptive terciles, not new model cutoffs.
            for group,positions in enumerate(np.array_split(np.argsort(sp[f'survival_{t}'].to_numpy(),kind='stable'),3),1):
                cc=c.iloc[positions]; km=KaplanMeierFitter().fit(cc['OS [months]'],cc['Death Event'])
                calibration.append({'task':'survival','model':kind,'horizon':t,'group':group,'n':len(cc),
                                    'predicted':float(sp.iloc[positions][f'survival_{t}'].mean()),'observed':float(km.predict(t)),
                                    'n_at_risk':int(cc['OS [months]'].ge(t).sum())})
        for group,positions in enumerate(np.array_split(np.argsort(rp.probability_CR1.to_numpy(),kind='stable'),3),1):
            calibration.append({'task':'remission','model':kind,'horizon':None,'group':group,'n':len(positions),
                                'predicted':float(rp.iloc[positions].probability_CR1.mean()),'observed':float(cr1(c.iloc[positions]).mean()),'n_at_risk':None})
    csv(out/'calibration_validation.csv',calibration)
    bootstrap=[];rng=np.random.default_rng(CONFIG['seed']+999);failures=[]
    bys={k:s[s.model.eq(k)].set_index('ID').loc[c.index] for k in KINDS};byr={k:r[r.model.eq(k)].set_index('ID').loc[c.index] for k in KINDS}
    for i in range(CONFIG['bootstrap_external']):
        draw=rng.integers(0,len(c),len(c));cb=c.iloc[draw]
        try:
            for k in KINDS:
                bootstrap.append({'iteration':i,'model':k,'task':'survival',**survival_metrics(bundle['y_train'],cb,bys[k].iloc[draw])})
                bootstrap.append({'iteration':i,'model':k,'task':'remission',**remission_metrics(cb,byr[k].iloc[draw])})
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
                    'n_censored_before_24':int((c['Death Event'].eq(0)&c['OS [months]'].lt(24)).sum())})
    jsave(out/'external_receipt.json',receipt)
    print('External evaluation saved',receipt['n'],flush=True)

def run(root,stage):
    with threadpool_limits(limits=2):
        if stage=='prepare':prepare(root)
        elif stage=='internal':internal(root)
        elif stage=='external':external(root)
        else:raise ValueError(stage)
