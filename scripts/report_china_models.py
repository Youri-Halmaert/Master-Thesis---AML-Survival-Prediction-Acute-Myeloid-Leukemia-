"""Verify complete Chinese nested validation and export comparable summaries."""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import joblib,numpy as np,pandas as pd
from lifelines import KaplanMeierFitter
from src import aml_china_models as m
from src import aml_imputed_validation as core
from src.aml_model_labels import LABELS

OUT=ROOT/'outputs/09_chine_modeles'

def report():
    raw,p,ann,panels,pathways=m.load_data(ROOT)
    man=m.manifest(ROOT,p,panels,pathways)
    assert json.loads((OUT/'manifest.json').read_text(encoding='utf8'))==man
    core.csv(OUT/'target_proteins.csv',[
        {'category':'Target proteins','panel':panel,'article_gene':'CYRIB' if gene=='FAM49B' else gene,
         'german_data_gene':gene,'accession':m.targets.ACCESSIONS[gene],'chinese_protein_group':group}
        for panel,groups in panels.items() for gene,group in zip(m.targets.PANELS[panel],groups)])
    metrics=[];predictions=[];choices=[];failures=[];shap=[];checks=[];variance=[];audit=[]
    for ep in ['OS','EFS']:
        c=m.clinical(raw,ep)
        for repeat in range(1,4):
            seen=[]
            seed=m.pool.SEED+(repeat-1)*1000
            expected_splits=list(m.StratifiedKFold(5,shuffle=True,random_state=seed).split(p,c['Death Event']))
            for fold in range(1,6):
                result=joblib.load(OUT/ep/f'repeat_{repeat}_fold_{fold}.joblib')
                assert result['manifest']==man
                train,test=result['train_ids'],result['test_ids']
                ea,eb=expected_splits[fold-1]
                assert train==list(c.index[ea]) and test==list(c.index[eb])
                assert not set(train)&set(test) and set(train)|set(test)==set(c.index)
                seen+=test; inner_seen=[]
                expected_inner=list(m.StratifiedKFold(3,shuffle=True,random_state=seed+fold).split(p.loc[train],c.loc[train,'Death Event']))
                for split,(ia,ib) in zip(result['inner'],expected_inner):
                    a,b=split['train_ids'],split['test_ids']
                    assert a==list(c.loc[train].index[ia]) and b==list(c.loc[train].index[ib])
                    assert not set(a)&set(b) and set(a)|set(b)==set(train)
                    inner_seen+=b
                assert sorted(inner_seen)==sorted(train)
                tag={'endpoint':ep,'repeat':repeat,'fold':fold}
                for choice in result['choices']:
                    if choice['status']!='ok' or choice['model'] in ['null','inner_selected']: continue
                    rows=[x for x in result['tuning'] if x['protocol']==choice['protocol'] and x['model']==choice['model']]
                    candidate,score=m.opt.select_candidate(rows)
                    assert json.loads(choice['params'])==m.grid(choice['protocol'],choice['model'])[candidate]
                    np.testing.assert_allclose(choice['inner_score'],score,rtol=1e-12)
                audit.append({**tag,'train_ids':train,'test_ids':test,'inner':result['inner']})
                for key, dest in [('metrics',metrics),('choices',choices),('failures',failures),('shap',shap),('shap_checks',checks),('pca_variance',variance)]:
                    dest.extend([{**tag,**row} for row in result[key]])
                pr=result['predictions'].copy()
                assert not pr.duplicated(['protocol','model','ID']).any()
                for (protocol,model),g in pr.groupby(['protocol','model']):
                    assert set(g.ID)==set(test)
                    expected=next(x for x in result['metrics'] if x['protocol']==protocol and x['model']==model)
                    recomputed=core.survival_metrics(core.outcomes(c.loc[train]),c.loc[g.ID],g)
                    for metric in m.METRICS: np.testing.assert_allclose(recomputed[metric],expected[metric],rtol=1e-12)
                # The strategy must be determined solely by inner scores.
                strategy=[x for x in result['choices'] if x['model']=='inner_selected' and x['status']=='ok']
                if strategy:
                    eligible=[x for x in result['choices'] if x['protocol']=='08' and x['model'] not in ['previous_clinical','inner_selected'] and x['status']=='ok']
                    assert len(eligible)==10
                    assert strategy[0]['selected_model']==max(eligible,key=lambda x:x['inner_score'])['model']
                    a=pr[pr.model.eq('inner_selected')].set_index('ID').sort_index()
                    b=pr[pr.protocol.eq('08') & pr.model.eq(strategy[0]['selected_model'])].set_index('ID').sort_index()
                    np.testing.assert_allclose(a[['risk','survival_12','survival_24']],b[['risk','survival_12','survival_24']])
                predictions.append(pr.assign(**tag))
            assert sorted(seen)==sorted(c.index), (ep,repeat,'OOF coverage')
    mf=pd.DataFrame(metrics);pf=pd.concat(predictions,ignore_index=True);cf=pd.DataFrame(choices)
    previous=mf[mf.protocol.eq('08')&mf.model.eq('previous_clinical')&mf['repeat'].eq(1)].set_index(['endpoint','fold']).sort_index()
    clinical06=mf[mf.protocol.eq('06')&mf.model.eq('clinical')].set_index(['endpoint','fold']).sort_index()
    np.testing.assert_allclose(previous[m.METRICS],clinical06[m.METRICS],rtol=1e-10,atol=1e-12)
    summaries=[];repeat_rows=[]
    for ep in ['OS','EFS']:
        for protocol in ['06','07','08']:
            models=m.variants(protocol)+(['inner_selected'] if protocol=='08' else [])
            reps=3 if protocol=='08' else 1
            for name in models:
                g=mf[mf.endpoint.eq(ep)&mf.protocol.eq(protocol)&mf.model.eq(name)]
                complete=len(g)==5*reps
                row={'endpoint':ep,'protocol':protocol,'model':name,'cohort':'China','n':len(raw),'repeats':reps,'completed_folds':len(g),'expected_folds':5*reps,'status':'ok' if complete else 'incomplete'}
                for metric in m.METRICS:
                    row[metric]=g.groupby('repeat')[metric].mean().mean() if complete else np.nan
                summaries.append(row)
                for repeat,gr in g.groupby('repeat'):
                    repeat_rows.append({'endpoint':ep,'protocol':protocol,'model':name,'repeat':repeat,**{k:gr[k].mean() if len(gr)==5 else np.nan for k in m.METRICS}})
    summary=pd.DataFrame(summaries);sr=pd.DataFrame(repeat_rows)
    assert len(summary)==52
    calibration=[]
    for (ep,protocol,name,repeat),g in pf.groupby(['endpoint','protocol','model','repeat']):
        if len(g)!=len(raw): continue
        c=m.clinical(raw,ep).loc[g.ID]
        for horizon in [12,24]:
            probabilities=g[f'survival_{horizon}'].to_numpy()
            groups=pd.qcut(probabilities,3,duplicates='drop',labels=False)
            for group in np.unique(groups[~pd.isna(groups)]):
                mask=groups==group
                km=KaplanMeierFitter().fit(c.loc[mask,'OS [months]'],c.loc[mask,'Death Event'])
                calibration.append({'endpoint':ep,'protocol':protocol,'model':name,'repeat':repeat,'horizon':horizon,'tertile':int(group)+1,'n':int(mask.sum()),'predicted_survival':float(probabilities[mask].mean()),'observed_KM':float(km.predict(horizon))})
    diffs=[]
    for ep in ['OS','EFS']:
        z=sr[sr.endpoint.eq(ep)&sr.protocol.eq('08')]
        for name in z.model.unique():
            for reference in ['previous_clinical']+(['clinical_forest'] if name.endswith('_forest') else ['clinical_linear']):
                if name==reference: continue
                a=z[z.model.eq(name)].set_index('repeat');b=z[z.model.eq(reference)].set_index('repeat')
                if len(a)!=3 or len(b)!=3: continue
                for metric in m.METRICS:
                    d=a[metric]-b[metric]
                    diffs.append({'endpoint':ep,'model':name,'reference':reference,'metric':metric,'mean_difference':d.mean(),'min_repeat_difference':d.min(),'max_repeat_difference':d.max(),'better_repeats':int((d>0 if 'cindex' in metric else d<0).sum())})
    for filename,frame in [('metrics',mf),('predictions',pf),('choices',cf),('failures',pd.DataFrame(failures)),('comparaison_modeles',summary),('scores_par_repetition',sr),('calibration_descriptive',pd.DataFrame(calibration)),('differences_appariees',pd.DataFrame(diffs)),('shap_folds',pd.DataFrame(shap)),('shap_checks',pd.DataFrame(checks)),('pca_variance',pd.DataFrame(variance))]:
        frame.to_csv(OUT/f'{filename}.csv',index=False,encoding='utf-8-sig')
    sf=pd.DataFrame(shap)
    sf['weighted_abs']=sf.mean_abs_shap*sf.n;sf['weighted_se']=sf.mean_mc_se*sf.n
    ss=sf.groupby(['endpoint','protocol','model','feature','method'],as_index=False)[['weighted_abs','weighted_se','n']].sum()
    ss['mean_abs_shap']=ss.weighted_abs/ss.n;ss['mean_mc_se']=ss.weighted_se/ss.n
    mapping=dict(zip(ann['PG.ProteinGroups'],ann['PG.Genes']))
    ss['gene']=ss.feature.map(mapping).fillna(ss.feature)
    ss.drop(columns=['weighted_abs','weighted_se']).to_csv(OUT/'shap_summary.csv',index=False,encoding='utf-8-sig')
    assert pd.DataFrame(checks).max_additivity_error.max()<1e-6
    core.jsave(OUT/'audit_partitions.json',audit)
    verification={'passed':True,'patients':len(raw),'outer_partitions':30,'inner_partitions':90,'model_endpoint_rows':len(summary),'complete_rows':int(summary.status.eq('ok').sum()),'prediction_rows':len(pf),'expected_prediction_rows_if_complete':2*374*(14+12*3),'remission_available':False,'metrics_recomputed':True,'shap_additivity_max_error':float(pd.DataFrame(checks).max_additivity_error.max()),'failed_candidates':len(failures)}
    core.jsave(OUT/'verification.json',verification)
    print(json.dumps(verification,indent=2))
    # Preserve the German table's labels, categories and numeric column order.
    payload={'OS':[],'EFS':[],'Remission':[]}
    for row in sorted(summaries,key=lambda r:(r['endpoint'],-int(r['protocol']),r['model'])):
        name,category=LABELS[row['model']]
        vals=[None if pd.isna(row[k]) else row[k] for k in m.METRICS]
        payload[row['endpoint']].append([row['protocol'],name,category,'Chine',len(raw),row['repeats'],*vals,row['model'],'Complet' if row['status']=='ok' else 'Indisponible : plis incomplets'])
    (ROOT/'tmp/china_metrics_recap.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf8')

if __name__=='__main__': report()
