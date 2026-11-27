"""Chinese analogues of German 06/07/08 with endpoint-safe nested validation."""
from pathlib import Path
import json
import importlib.metadata
import joblib
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest
from lifelines import KaplanMeierFitter
from src import aml_imputed_validation as core
from src import aml_pool as pool
from src import aml_targets as targets
from src import aml_optimisation as opt
from src.aml_associations import read_references

METRICS = ['uno_cindex_36','harrell_cindex','brier_12','brier_24']
CLINICAL = ['age','sex_male','ELN_Intermediate','ELN_Adverse']

def load_data(root):
    folder=Path(root)/'données chinoises'
    raw=pd.read_excel(folder/'blood_bld-2024-027692-mmc2.xlsx',header=1).set_index('Sample_ID')
    raw.index.name='ID'
    ann=pd.read_csv(folder/'Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv')
    assert raw.index.is_unique and ann['PG.ProteinGroups'].is_unique
    assert set(raw.index)==set(ann.columns[2:])
    p=ann.set_index('PG.ProteinGroups')[raw.index].T.astype(float)
    assert p.shape==(374,10016) and np.isfinite(p.to_numpy()).all()
    assert raw.Sex.isin(['M','F']).all() and raw.Age.notna().all()
    assert raw.ELN_risk_2017.isin(['Favorable','Intermediate','Adverse']).all()
    for ep in ['OS','EFS']:
        assert raw[ep].gt(0).all() and raw[ep+'_status'].isin([0,1]).all()
    assert 'CR1' not in raw
    panels={}
    for panel, genes in targets.PANELS.items():
        panels[panel]=[]
        for gene in genes:
            accession=targets.ACCESSIONS[gene]
            matches=ann.loc[ann['PG.ProteinGroups'].str.split(';').map(lambda x: accession in x)]
            assert len(matches)==1, (gene,len(matches))
            panels[panel].append(matches.iloc[0]['PG.ProteinGroups'])
    a=ann.iloc[:,:2].dropna().copy()
    a=a[~a['PG.Genes'].str.contains(';',regex=False)].sort_values('PG.ProteinGroups').drop_duplicates('PG.Genes')
    mapping=dict(zip(a['PG.Genes'],a['PG.ProteinGroups']))
    _,_,reactome=read_references(Path(root)/'data/references')
    pathways={k:[mapping[g] for g in sorted(reactome[k]['genes']) if g in mapping] for k in opt.PATHWAYS}
    assert all(len(x)>=3 for x in pathways.values())
    return raw,p,ann,panels,pathways

def clinical(raw,endpoint):
    c=raw.rename(columns={'Age':'Age at Diagnosis [Years]','ELN_risk_2017':'ELN2017'}).copy()
    c['Sex']=c.Sex.str.lower()
    c['OS [months]']=c[endpoint]/30.4375
    c['Death Event']=c[endpoint+'_status']
    return c

def variants(protocol):
    if protocol=='06': return ['null']+pool.MODELS
    if protocol=='07': return [f'target_{p}_{f}' for p in targets.PANELS for f in targets.FAMILIES]
    return opt.MODEL_NAMES

def panel_family(name):
    for panel in targets.PANELS:
        if name.startswith('target_'+panel+'_'): return panel,name.rsplit('_',1)[1]
    raise ValueError(name)

def grid(protocol,name):
    if name=='null': return [{}]
    if protocol=='06': return pool.grid('survival',name)
    if protocol=='07':
        panel,family=panel_family(name)
        return targets.parameters('survival',family,panel)
    return opt.grids('survival',name)

class Designs:
    def fit(self,p,c,panels,pathways,baseline):
        self.pre=core.Preprocessor().fit(p,c)
        cp,pp=self.pre.transform(p,c)
        self.panels={k:[self.pre.genes.index(g) for g in v if g in self.pre.genes] for k,v in panels.items()}
        assert all(len(self.panels[k])==len(v) for k,v in panels.items()), 'Constant target protein'
        self.pathways=[[self.pre.genes.index(g) for g in v if g in self.pre.genes] for v in pathways.values()]
        assert all(len(v)>=3 for v in self.pathways)
        self.path_scaler=StandardScaler().fit(self.path_scores(pp))
        self.pca=PCA(n_components=25,svd_solver='randomized',random_state=pool.SEED).fit(pp)
        self.pca_scaler=StandardScaler().fit(self.pca.transform(pp))
        self.old_pcas={n:PCA(n_components=n,svd_solver='randomized',random_state=pool.SEED).fit(pp) for n in [5,15]} if baseline else {}
        self.panel_pcas={k:{n:PCA(n_components=n,svd_solver='full').fit(pp[:,ids]) for n in range(1,len(ids)+1)} for k,ids in self.panels.items()} if baseline else {}
        return self
    def path_scores(self,p): return np.column_stack([p[:,i].mean(axis=1) for i in self.pathways])
    def transform(self,p,c):
        cp,pp=self.pre.transform(p,c)
        return {'c':cp,'p':pp,'pc':self.pca_scaler.transform(self.pca.transform(pp)),
                'path':self.path_scaler.transform(self.path_scores(pp))}
    def design(self,d,protocol,name,params):
        cp,pp=d['c'],d['p']
        if name in ['clinical','previous_clinical','clinical_linear','clinical_forest']: return cp
        if protocol=='06':
            z=self.old_pcas[params['components']].transform(pp) if name.startswith('pca') else pp
            return np.column_stack([cp,z]) if name.endswith('combined') else z
        if protocol=='07':
            panel,family=panel_family(name); z=pp[:,self.panels[panel]]
            if family=='pca': z=self.panel_pcas[panel][params['components']].transform(z)
            return np.column_stack([cp,z])
        rep=name.rsplit('_',1)[0]
        if rep=='pca': z=d['pc'][:,:params['components']]
        elif rep=='pathways': z=d['path']
        else: z=pp[:,self.panels['mito_panel_5' if rep=='mito' else 'therapeutic_targets_2']]
        return np.column_stack([cp,z])

def fit(protocol,name,params,x,c,baseline=False):
    if protocol=='08': return opt.fit('survival',name,params,x,c)
    family=panel_family(name)[1] if protocol=='07' else name.split('_')[0]
    if family=='forest':
        model=RandomSurvivalForest(n_estimators=200,min_samples_leaf=params['leaf'],max_features='sqrt',n_jobs=1,random_state=pool.SEED)
    elif family in ['clinical','pca']:
        model=CoxPHSurvivalAnalysis(alpha=params.get('alpha',1e-4))
    else:
        penalty=np.ones(x.shape[1])
        if protocol=='07' or name.endswith('combined'): penalty[:4]=0
        kwargs=dict(l1_ratio=.5,penalty_factor=penalty,max_iter=10000,tol=1e-6)
        probe=core.checked_fit(CoxnetSurvivalAnalysis(n_alphas=2,alpha_min_ratio=.95,**kwargs),x,core.outcomes(c),name+'/probe',[])
        fractions=[v for v in [1.,.5,.2,.1,.05] if v>=params['fraction']]
        model=CoxnetSurvivalAnalysis(alphas=probe.alphas_[0]*np.array(fractions),fit_baseline_model=baseline,**kwargs)
    return core.checked_fit(model,x,core.outcomes(c),name,[])

def explain(pre,protocol,name,params,model,da,db,xa,xb,seed):
    nc=4 if protocol=='07' or name.endswith('combined') or name=='clinical' else 0
    if protocol=='07':
        panel,family=panel_family(name); ids=pre.panels[panel]
        names=CLINICAL+[pre.pre.genes[i] for i in ids]
        pca=pre.panel_pcas[panel][params['components']] if family=='pca' else None
        a,b=np.column_stack([da['c'],da['p'][:,ids]]),np.column_stack([db['c'],db['p'][:,ids]])
    else:
        names=CLINICAL if name=='clinical' else (CLINICAL if nc else [])+pre.pre.genes
        pca=pre.old_pcas[params['components']] if name.startswith('pca') else None
        a,b=(xa,xb) if pca is None else ((np.column_stack([da['c'],da['p']]),np.column_stack([db['c'],db['p']])) if nc else (da['p'],db['p']))
    if isinstance(model,RandomSurvivalForest):
        if protocol=='07':
            values,se,base=targets.individual_forest_shap(model,xa,xb,'survival',seed)
            method='individual_MC32'
        else:
            values,se,base,names,_=pool.grouped_forest_shap(model,xa,xb,names,nc,'survival',seed)
            method='grouped_MC32'
    else:
        beta=model.coef_[:,-1] if isinstance(model,CoxnetSurvivalAnalysis) else model.coef_.ravel()
        if pca is not None: beta=np.r_[beta[:nc],pca.components_.T@beta[nc:]]
        base=float(model.predict(xa).mean()); values=(b-a.mean(axis=0))*beta
        se=np.zeros_like(values);method='exact_linear'
    error=float(np.max(abs(base+values.sum(axis=1)-model.predict(xb))))
    assert error<1e-6
    rows=[{'feature':n,'mean_abs_shap':float(abs(values[:,j]).mean()),'mean_mc_se':float(se[:,j].mean()),'n':len(xb),'method':method} for j,n in enumerate(names)]
    return rows,{'max_additivity_error':error,'method':method}

def manifest(root,p,panels,pathways):
    files=['src/aml_china_models.py','src/aml_pool.py','src/aml_targets.py','src/aml_optimisation.py','src/aml_imputed_validation.py','src/aml_associations.py','PROTOCOLE_09_CHINE_MODELES.md',
           'données chinoises/blood_bld-2024-027692-mmc2.xlsx','données chinoises/Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv','data/references/ReactomePathways.gmt.zip']
    return {'patients':len(p),'proteins':p.shape[1],'panels':panels,'pathways':pathways,'seed':pool.SEED,
            'sha256':{f:core.digest(root/f) for f in files},'versions':{n:importlib.metadata.version(n) for n in ['numpy','pandas','scikit-learn','scikit-survival']},
            'grids':{pr:{n:grid(pr,n) for n in variants(pr)} for pr in ['06','07','08']}}

def run(root,endpoint,only_fold=None,only_repeat=None):
    root=Path(root); out=root/'outputs/09_chine_modeles';out.mkdir(parents=True,exist_ok=True)
    raw,p,ann,panels,pathways=load_data(root);c=clinical(raw,endpoint)
    man=manifest(root,p,panels,pathways)
    mp=out/'manifest.json'
    if mp.exists(): assert json.loads(mp.read_text())==man,'Stale run manifest'
    else: core.jsave(mp,man)
    ann.iloc[:,:2].to_csv(out/'annotation_proteines.csv',index=False)
    core.csv(out/'pathway_membership.csv',[{'pathway':k,'protein_group':v} for k,vs in pathways.items() for v in vs])
    epout=out/endpoint;epout.mkdir(exist_ok=True)
    for repeat in range(1,4):
        if only_repeat and repeat!=only_repeat: continue
        seed=pool.SEED+(repeat-1)*1000
        for fold,(a,b) in enumerate(StratifiedKFold(5,shuffle=True,random_state=seed).split(p,c['Death Event']),1):
            if only_fold and fold!=only_fold: continue
            checkpoint=epout/f'repeat_{repeat}_fold_{fold}.joblib'
            if checkpoint.exists():
                assert joblib.load(checkpoint)['manifest']==man
                continue
            pa,ca,pb,cb=p.iloc[a],c.iloc[a],p.iloc[b],c.iloc[b]
            models=[(pr,n) for pr in (['06','07','08'] if repeat==1 else ['08']) for n in variants(pr) if n!='null']
            tuning=[];failures=[];audit=[]
            print(endpoint,repeat,fold,'tuning',flush=True)
            for inner,(ia,ib) in enumerate(StratifiedKFold(3,shuffle=True,random_state=seed+fold).split(pa,ca['Death Event']),1):
                pre=Designs().fit(pa.iloc[ia],ca.iloc[ia],panels,pathways,repeat==1)
                da,db=pre.transform(pa.iloc[ia],ca.iloc[ia]),pre.transform(pa.iloc[ib],ca.iloc[ib])
                audit.append({'inner':inner,'train_ids':list(ca.index[ia]),'test_ids':list(ca.index[ib])})
                for pr,name in models:
                    for candidate,params in enumerate(grid(pr,name)):
                        try:
                            model=fit(pr,name,params,pre.design(da,pr,name,params),ca.iloc[ia])
                            score=core.uno(core.outcomes(ca.iloc[ia]),core.outcomes(ca.iloc[ib]),model.predict(pre.design(db,pr,name,params)))
                            assert np.isfinite(score)
                            tuning.append({'protocol':pr,'model':name,'candidate':candidate,'inner':inner,'score':score})
                        except (ValueError,RuntimeError,ArithmeticError) as e:
                            failures.append({'stage':'inner','protocol':pr,'model':name,'candidate':candidate,'inner':inner,'error':str(e)})
                print(endpoint,repeat,fold,'inner',inner,'complete',flush=True)
            pre=Designs().fit(pa,ca,panels,pathways,repeat==1)
            da,db=pre.transform(pa,ca),pre.transform(pb,cb)
            metrics=[];predictions=[];choices=[];shap=[];checks=[];variance=[]
            pred_by_name={};choice_by_name={}
            for pr,name in ([('06','null')] if repeat==1 else [])+models:
                try:
                    if name=='null':
                        km=KaplanMeierFitter().fit(ca['OS [months]'],ca['Death Event'])
                        risk=np.zeros(len(cb));prob=np.tile(km.predict([12.,24.]).to_numpy(),(len(cb),1));params={};score=None
                    else:
                        rows=[v for v in tuning if v['protocol']==pr and v['model']==name]
                        if not rows: raise RuntimeError('No valid inner candidate')
                        candidate,score=opt.select_candidate(rows)
                        params=grid(pr,name)[candidate]
                        xa,xb=pre.design(da,pr,name,params),pre.design(db,pr,name,params)
                        model=fit(pr,name,params,xa,ca,True)
                        risk=model.predict(xb)
                        prob=np.array([f([12.,24.]) for f in model.predict_survival_function(xb)])
                    assert np.isfinite(risk).all() and np.isfinite(prob).all()
                    assert ((prob>=0)&(prob<=1)).all() and (prob[:,1]<=prob[:,0]+1e-12).all()
                    pred=pd.DataFrame({'ID':cb.index,'risk':risk,'survival_12':prob[:,0],'survival_24':prob[:,1]})
                    result=core.survival_metrics(core.outcomes(ca),cb,pred)
                    metrics.append({'protocol':pr,'model':name,'n':len(cb),**result})
                    predictions.append(pred.assign(protocol=pr,model=name))
                    choices.append({'protocol':pr,'model':name,'inner_score':score,'params':json.dumps(params),'status':'ok'})
                    if pr=='08': pred_by_name[name]=pred;choice_by_name[name]=score
                    if pr in ['06','07'] and name!='null':
                        rows,check=explain(pre,pr,name,params,model,da,db,xa,xb,seed+fold)
                        shap.extend([{'protocol':pr,'model':name,**r} for r in rows]);checks.append({'protocol':pr,'model':name,**check})
                    if 'components' in params:
                        if pr=='06': pc=pre.old_pcas[params['components']]
                        elif pr=='07': pc=pre.panel_pcas[panel_family(name)[0]][params['components']]
                        else: pc=pre.pca
                        variance.append({'protocol':pr,'model':name,'components':params['components'],'explained_variance':float(pc.explained_variance_ratio_[:params['components']].sum())})
                except (ValueError,RuntimeError,ArithmeticError) as e:
                    failures.append({'stage':'outer','protocol':pr,'model':name,'error':str(e)})
                    choices.append({'protocol':pr,'model':name,'status':'unavailable','error':str(e)})
            names=[n for n in opt.MODEL_NAMES if n!='previous_clinical']
            if all(n in pred_by_name for n in names):
                chosen=max(names,key=lambda n:choice_by_name[n]);pred=pred_by_name[chosen]
                predictions.append(pred.assign(protocol='08',model='inner_selected'))
                metrics.append({'protocol':'08','model':'inner_selected','n':len(cb),**core.survival_metrics(core.outcomes(ca),cb,pred)})
                choices.append({'protocol':'08','model':'inner_selected','selected_model':chosen,'inner_score':choice_by_name[chosen],'status':'ok'})
            else: choices.append({'protocol':'08','model':'inner_selected','status':'unavailable','error':'Incomplete candidate set'})
            result={'manifest':man,'repeat':repeat,'fold':fold,'endpoint':endpoint,'train_ids':list(ca.index),'test_ids':list(cb.index),'inner':audit,'tuning':tuning,'failures':failures,
                    'metrics':metrics,'predictions':pd.concat(predictions,ignore_index=True),'choices':choices,'shap':shap,'shap_checks':checks,'pca_variance':variance}
            temp=checkpoint.with_suffix('.tmp');joblib.dump(result,temp);temp.replace(checkpoint)
            print(endpoint,repeat,fold,'SAVED',len(metrics),'metrics',len(failures),'failures',flush=True)
