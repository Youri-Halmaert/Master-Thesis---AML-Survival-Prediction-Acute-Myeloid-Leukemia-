"""Frozen selection: extend survival curves to 6/12/18/24 months, no retuning."""
import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='2'
import sys,json,hashlib,warnings
from pathlib import Path
import numpy as np,pandas as pd,joblib
from threadpoolctl import threadpool_limits
from sklearn.metrics import roc_auc_score,confusion_matrix,f1_score,log_loss
from sksurv.metrics import brier_score,cumulative_dynamic_auc
from sksurv.util import Surv
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'outputs/11_analyse_nouveaux_20261112'))
import model as newer
from model import Preprocessor  # historical __main__.Preprocessor in the original checkpoints
from src import aml_pool as pool,aml_optimisation as opt,aml_china_models as china
H=np.array([6.,12.,18.,24.]);CLASSES=['≤6 mois','>6–12 mois','>12–18 mois','>18–24 mois','>24 mois']
selection=json.loads((ROOT/'outputs/16_recapitulatif_20261118/recap_data.json').read_text(encoding='utf-8'))['selected']
selection=[s for s in selection if s['task']=='OS'];assert len(selection)==22
manifest={};checks=[];errors=[]
def source(p):
 p=Path(p);manifest[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return p
source(ROOT/'outputs/16_recapitulatif_20261118/recap_data.json')
def outcomes(c):return Surv.from_arrays(c.event.astype(bool),c.time.astype(float))
def cap(y):
 y=y.copy();y['event']&=y['time']<=48;y['time']=np.minimum(y['time'],48);return y
def normalized(c):
 if 'time' in c:return c.copy()
 return c.rename(columns={'OS [months]':'time','Death Event':'event'}).copy()
def probs(model,x):
 funcs=model.predict_survival_function(x)
 for f in funcs:assert f.domain[0]<=6 and f.domain[1]>=24,('Unsupported horizon',f.domain)
 v=np.array([f(H) for f in funcs]);assert np.isfinite(v).all() and ((v>=0)&(v<=1)).all() and (np.diff(v,axis=1)<=1e-10).all()
 return v
def category(c):
 known=c.event.astype(bool)&c.time.le(24)|c.time.ge(24)
 observed=np.full(len(c),-1,dtype=int)
 death=c.event.astype(bool)&c.time.le(24)
 observed[death]=np.searchsorted(H,c.time[death],side='left')
 observed[known&~death]=4
 return observed,known.to_numpy()
test=pd.DataFrame({'time':[6.,12.,18.,24.,24.,5.,30.],'event':[1,1,1,1,0,0,1]})
assert category(test)[0].tolist()==[0,1,2,3,4,-1,4]
def class_probs(s):
 p=np.column_stack([1-s[:,0],s[:,:-1]-s[:,1:],s[:,-1]])
 assert (p>=-1e-12).all();p=np.maximum(p,0);np.testing.assert_allclose(p.sum(axis=1),1,atol=1e-12);return p

all_predictions=[];foldmetrics=[];multimetrics=[];confusions=[]
def evaluate(name,model,rep,fold,ca,cb,s,risk,old,reused):
 base=dict(cohorte=name,modele=model,repeat=rep,fold=fold)
 old=old.set_index('ID').loc[cb.index]
 np.testing.assert_allclose(s[:,[1,3]],old[['survival_12','survival_24']],atol=1e-8,rtol=1e-7)
 np.testing.assert_allclose(risk,old.risk,atol=1e-7,rtol=1e-7)
 checks.append(dict(base,probability_max_difference=float(np.max(np.abs(s[:,[1,3]]-old[['survival_12','survival_24']].to_numpy()))),mode=reused,n_train=len(ca),n_test=len(cb)))
 a=normalized(ca);b=normalized(cb);ya=cap(outcomes(a));yb=cap(outcomes(b))
 p=class_probs(s);observed,knownclass=category(b);chosen=p.argmax(axis=1)
 data=pd.DataFrame({'ID':b.index,'time':b.time.to_numpy(),'event':b.event.astype(bool).to_numpy(),'risk':risk,'observed_class':observed,'predicted_class':chosen})
 for j,t in enumerate(H):data[f'survival_{int(t)}']=s[:,j]
 for j in range(5):data[f'class_probability_{j}']=p[:,j]
 for k,v in base.items():data[k]=v
 all_predictions.append(data)
 for j,t in enumerate(H):
  known=(b.time>=t)|(b.event.astype(bool)&(b.time<=t));y=(b.event.astype(bool)&(b.time<=t))[known].to_numpy();q=(1-s[:,j])[known];dec=q>=.5
  tn,fp,fn,tp=confusion_matrix(y,dec,labels=[False,True]).ravel();sens=tp/(tp+fn) if tp+fn else np.nan;spec=tn/(tn+fp) if tn+fp else np.nan
  row=dict(base,horizon=int(t),n=len(b),evaluables=int(known.sum()),non_evaluables=int((~known).sum()),deces=int(y.sum()),vivants=int((~y).sum()),vp=int(tp),vn=int(tn),fp=int(fp),fn=int(fn),accuracy=float((dec==y).mean()),balanced_accuracy=(sens+spec)/2,sensitivity=sens,specificity=spec)
  for key,fnmetric in [('brier_ipcw',lambda:brier_score(ya,yb,s[:,j,None],[t])[1][0]),('auc_ipcw',lambda:cumulative_dynamic_auc(ya,yb,1-s[:,j],[t])[0][0])]:
   try:row[key]=float(fnmetric())
   except (ValueError,ArithmeticError) as e:row[key]=np.nan;errors.append(dict(base,horizon=int(t),metric=key,error=str(e)))
  foldmetrics.append(row)
 y=observed[knownclass];q=p[knownclass];pr=chosen[knownclass]
 cm=confusion_matrix(y,pr,labels=list(range(5)))
 recall=np.divide(np.diag(cm),cm.sum(axis=1),out=np.full(5,np.nan),where=cm.sum(axis=1)>0)
 multimetrics.append(dict(base,n=len(b),evaluables=len(y),non_evaluables=int((~knownclass).sum()),accuracy=float((pr==y).mean()),balanced_accuracy_5=float(np.mean(recall)),macro_f1_5=float(f1_score(y,pr,labels=list(range(5)),average='macro',zero_division=0)) if (cm.sum(axis=1)>0).all() else np.nan,log_loss=float(log_loss(y,q,labels=list(range(5)))),brier_multiclass=float(np.mean(np.sum((q-np.eye(5)[y])**2,axis=1))),classes_present=int((cm.sum(axis=1)>0).sum())))
 for i in range(5):
  for j in range(5):confusions.append(dict(base,observed=CLASSES[i],predicted=CLASSES[j],n=int(cm[i,j])))

with threadpool_limits(limits=2):
 for name in ['Allemagne','BeatAML','CPTAC','Chine']:
  selected=[s['model'] for s in selection if s['cohort']==name]
  if name=='Allemagne':
   source(ROOT/'outputs/04_impute_sexe_remission_validation/prepared.joblib');source(ROOT/'outputs/04_impute_sexe_remission_validation/clinique_validation_evaluation.csv')
   p,c=pool.load_data(ROOT);folder=ROOT/'outputs/08_optimisation';old=pd.read_csv(source(folder/'predictions.csv'));old=old[old.task.eq('survival')]
  elif name=='Chine':
   for f in (ROOT/'données chinoises').glob('*'):
    if f.name.startswith(('blood_','Protein_')):source(f)
   raw,p,ann,panels,pathways=china.load_data(ROOT);c=china.clinical(raw,'OS');folder=ROOT/'outputs/09_chine_modeles/OS'
   old=pd.read_csv(source(folder.parent/'predictions.csv'),dtype={'protocol':str});old=old[old.endpoint.eq('OS')&old.protocol.eq('08')]
  else:
   prepared=joblib.load(source(ROOT/'outputs/11_analyse_nouveaux_20261112/results/prepared.joblib'));p,c=prepared[name];folder=ROOT/f'outputs/11_analyse_nouveaux_20261112/results/{name}'
   old=pd.read_csv(source(folder/'predictions.csv')).rename(columns={'survival12':'survival_12','survival24':'survival_24'}).assign(repeat=1)
  for check in sorted(folder.glob('*.joblib')):
   if not check.name.startswith(('repeat_','fold_')):continue
   cp=joblib.load(source(check));rep=cp.get('repeat',1);fold=cp['fold'];train=cp['train_ids'];test=cp['test_ids']
   assert not set(train)&set(test) and set(train)|set(test)==set(c.index)
   ca,cb=c.loc[train],c.loc[test];pa,pb=p.loc[train],p.loc[test]
   if name=='Allemagne':designs=cp['pre'].transform(pb,cb)
   elif name=='Chine':
    pre=china.Designs().fit(pa,ca,panels,pathways,rep==1);da,db=pre.transform(pa,ca),pre.transform(pb,cb)
   else:designs=cp['preprocessor'].transform(pb,cb)
   for model in selected:
    if name=='Allemagne':
     choice=next(v for v in cp['choices'] if v['task']=='survival' and v['model']==model);m=cp['models'][('survival',model)];x=opt.design(designs,model,choice);mode='Modèle sauvegardé'
    elif name=='Chine':
     choice=next(v for v in cp['choices'] if v['protocol']=='08' and v['model']==model);params=json.loads(choice['params']);xa=pre.design(da,'08',model,params);x=pre.design(db,'08',model,params);m=china.fit('08',model,params,xa,ca,True);mode='Réentraînement à paramètres et partitions figés'
    else:
     choice=next(v for v in cp['choices'] if v['model']==model);m=cp['models'][model];x=newer.design(designs,model,choice);mode='Modèle sauvegardé'
    s=probs(m,x);risk=m.predict(x);previous=old[old.model.eq(model)&old['repeat'].eq(rep)&old.fold.eq(fold)]
    evaluate(name,model,rep,fold,ca,cb,s,risk,previous,mode)
   print(name,'répétition',rep,'pli',fold,'OK',flush=True)
  del p,c

pred=pd.concat(all_predictions,ignore_index=True);met=pd.DataFrame(foldmetrics);multi=pd.DataFrame(multimetrics);conf=pd.DataFrame(confusions)
assert not pred.duplicated(['cohorte','modele','repeat','ID']).any()
for sel in selection:
 g=pred[pred.cohorte.eq(sel['cohort'])&pred.modele.eq(sel['model'])]
 assert len(g)==sel['n']*sel['reps']
 for _,gg in g.groupby('repeat'):assert len(gg)==sel['n'] and gg.fold.nunique()==5
keys=['cohorte','modele','horizon'];scorecols=['brier_ipcw','auc_ipcw','accuracy','balanced_accuracy','sensitivity','specificity']
summary=[]
for key,g in met.groupby(keys,sort=False):
 row=dict(zip(keys,key));sel=next(s for s in selection if s['cohort']==key[0] and s['model']==key[1]);row.update(libelle=sel['label'],selection=sel['role'],n=sel['n'],repetitions=sel['reps'],plis_attendus=sel['reps']*5)
 assert len(g)==row['plis_attendus']
 for col in scorecols:
  row[col]=float(g.groupby('repeat')[col].mean().mean()) if g[col].notna().all() else np.nan
  row[col+'_plis_valides']=int(g[col].notna().sum())
  if g[col].notna().all():
   units=g.groupby('repeat')[col].mean() if sel['reps']>1 else g[col];row[col+'_sd']=float(units.std());row[col+'_min']=float(units.min());row[col+'_max']=float(units.max())
 for col in ['evaluables','non_evaluables','deces','vivants','vp','vn','fp','fn']:row[col]=float(g.groupby('repeat')[col].sum().mean())
 summary.append(row)
summary=pd.DataFrame(summary)
# Reproduce the archived Brier scores at 12/24 months, including fold averaging.
for sel in selection:
 for t in [12,24]:
  v=summary[(summary.cohorte==sel['cohort'])&(summary.modele==sel['model'])&(summary.horizon==t)].brier_ipcw.iloc[0]
  assert np.isclose(v,sel['metrics'][f'brier_{t}'],atol=1e-8,rtol=1e-7),(sel['cohort'],sel['model'],t,v)
# Multiclass scores use one OOF prediction per patient per repetition, then average repetitions.
multisummary=[];classcounts=[]
for sel in selection:
 g=pred[pred.cohorte.eq(sel['cohort'])&pred.modele.eq(sel['model'])];rr=[]
 for rep,gg in g.groupby('repeat'):
  valid=gg.observed_class.ge(0);y=gg.loc[valid,'observed_class'].to_numpy();pr=gg.loc[valid,'predicted_class'].to_numpy();q=gg.loc[valid,[f'class_probability_{j}' for j in range(5)]].to_numpy()
  cm=confusion_matrix(y,pr,labels=list(range(5)));recall=np.divide(np.diag(cm),cm.sum(axis=1),out=np.full(5,np.nan),where=cm.sum(axis=1)>0)
  rr.append(dict(accuracy=float((y==pr).mean()),balanced_accuracy_5=float(np.mean(recall)),macro_f1_5=float(f1_score(y,pr,labels=list(range(5)),average='macro',zero_division=0)) if np.isfinite(recall).all() else np.nan,log_loss=float(log_loss(y,q,labels=list(range(5)))),brier_multiclass=float(np.mean(np.sum((q-np.eye(5)[y])**2,axis=1)))))
 first=g[g['repeat'].eq(1)];known=first.observed_class.ge(0)
 row=dict(cohorte=sel['cohort'],modele=sel['model'],libelle=sel['label'],selection=sel['role'],n=sel['n'],evaluables=int(known.sum()),non_evaluables=int((~known).sum()),repetitions=sel['reps'])
 for col in rr[0]:row[col]=float(np.mean([r[col] for r in rr]))
 multisummary.append(row)
 if not any(x['cohorte']==sel['cohort'] for x in classcounts):
  for j,label in enumerate(CLASSES):classcounts.append(dict(cohorte=sel['cohort'],classe=label,n=int(first.observed_class.eq(j).sum())))
  classcounts.append(dict(cohorte=sel['cohort'],classe='Indéterminée (censure avant 24 mois)',n=int((~known).sum())))
for filename,df in [('predictions_horizons.csv',pred),('metrics_par_pli.csv',met),('comparaison_horizons.csv',summary),('classes_metrics_par_pli.csv',multi),('classes_confusions_par_pli.csv',conf),('comparaison_classes.csv',pd.DataFrame(multisummary)),('effectifs_classes.csv',pd.DataFrame(classcounts))]:df.to_csv(OUT/filename,index=False,encoding='utf-8-sig')
pd.DataFrame(checks).to_csv(OUT/'reproduction_12_24.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(errors,columns=['cohorte','modele','repeat','fold','horizon','metric','error']).to_csv(OUT/'metrics_non_estimables.csv',index=False,encoding='utf-8-sig')
def records(df):return json.loads(df.to_json(orient='records',force_ascii=False))
payload={'horizons':records(summary),'classes':records(pd.DataFrame(multisummary)),'counts':classcounts,'errors':errors,'selection':selection,'root':str(ROOT)}
(OUT/'resultats.json').write_text(json.dumps(payload,ensure_ascii=False,allow_nan=False),encoding='utf-8')
(OUT/'verification.json').write_text(json.dumps({'source_sha256':manifest,'predictions':len(pred),'horizon_summary_rows':len(summary),'class_summary_rows':len(multisummary),'models_folds_reproduced':len(checks),'maximum_probability_difference':max(x['probability_max_difference'] for x in checks),'all_archived_brier_12_24_reproduced':True,'errors':errors,'class_probabilities_sum_to_one':True,'train_test_disjoint':True,'one_prediction_per_patient_per_repeat':True,'horizons_months':H.tolist()},ensure_ascii=False,indent=2),encoding='utf-8')
print('COMPLETE',len(pred),'prédictions',len(summary),'lignes horizons',len(errors),'métriques non estimables',flush=True)
