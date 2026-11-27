from pathlib import Path
import json
import pandas as pd,numpy as np,joblib
from sklearn.metrics import confusion_matrix,f1_score,log_loss
from pooled_analysis import COHORTS,MODELS,LABELS
OUT=Path(__file__).resolve().parent
CLASSES={'12/24':['≤12 mois','>12–24 mois','>24 mois'],'6/12/18/24':['≤6 mois','>6–12 mois','>12–18 mois','>18–24 mois','>24 mois']}
manifest=json.loads((OUT/'manifest.json').read_text(encoding='utf-8'))
allpred=[];allmetrics=[];choices=[];errors=[];tuning=[];audit=[]
for scope in COHORTS+['Regroupe']:
 for fold in range(1,6):
  path=OUT/scope/f'fold_{fold}.joblib';assert path.exists(),path;r=joblib.load(path);assert r['manifest']==manifest
  assert set(r['train_ids']).isdisjoint(r['test_ids'])
  for inner in r['inner']:
   assert set(inner['train_ids']).isdisjoint(inner['test_ids']);assert set(inner['train_ids'])|set(inner['test_ids'])==set(r['train_ids'])
  strategy='Regroupé' if scope=='Regroupe' else 'Séparé'
  allpred.append(r['predictions'].assign(strategy=strategy,fold=fold))
  allmetrics.extend(dict(x,strategy=strategy,fold=fold) for x in r['metrics'])
  for target,key in [(choices,'choices'),(errors,'errors'),(tuning,'tuning')]:target.extend(dict(x,scope=scope,fold=fold) for x in r[key])
  audit.append({'scope':scope,'fold':fold,'n_train':len(r['train_ids']),'n_test':len(r['test_ids']),'models':len(r['choices']),'proteins':len(r['genes'])})
pred=pd.concat(allpred,ignore_index=True);met=pd.DataFrame(allmetrics)
assert not pred.duplicated(['strategy','model','ID']).any()
for model in MODELS:
 a=pred[(pred.model==model)&(pred.strategy=='Séparé')].sort_values('ID');b=pred[(pred.model==model)&(pred.strategy=='Regroupé')].sort_values('ID')
 assert len(a)==len(b)==912,(model,len(a),len(b));np.testing.assert_array_equal(a[['ID','fold']].to_numpy(),b[['ID','fold']].to_numpy());np.testing.assert_allclose(a.time,b.time)
probs=pred[[f'survival_{h}' for h in [6,12,18,24]]].to_numpy();assert np.isfinite(probs).all() and (np.diff(probs,axis=1)<=1e-10).all()
summary=[]
for (strategy,cohort,model,horizon),g in met.groupby(['strategy','cohort','model','horizon'],sort=False):
 assert len(g)==5 and g.fold.nunique()==5
 r={'strategy':strategy,'cohort':cohort,'model':model,'label':LABELS[model],'horizon':int(horizon),'n':int(g.n.sum())}
 for metric in ['brier','auc','uno36','harrell']:
  r[metric]=float(g[metric].mean()) if g[metric].notna().all() else np.nan;r[metric+'_folds']=int(g[metric].notna().sum());r[metric+'_sd']=float(g[metric].std()) if g[metric].notna().all() else np.nan
 summary.append(r)
summary=pd.DataFrame(summary)
def paired(df,keys,metrics):
 p=df[df.strategy=='Séparé'].merge(df[df.strategy=='Regroupé'],on=keys,suffixes=('_separe','_regroupe'),validate='one_to_one')
 for k in metrics:p['delta_'+k]=p[k+'_regroupe']-p[k+'_separe']
 return p
metrics=['brier','auc','uno36','harrell'];pair=paired(summary,['cohort','model','label','horizon','n'],metrics)
def macro_table(pair,group,metrics):
 rows=[]
 for key,g in pair.groupby(['model',group],sort=False):
  assert len(g)==4;row={'model':key[0],'label':LABELS[key[0]],group:key[1]}
  for metric in metrics:
   for suffix in ['separe','regroupe']:row[metric+'_'+suffix]=float(g[metric+'_'+suffix].mean()) if g[metric+'_'+suffix].notna().all() else np.nan
   row['delta_'+metric]=row[metric+'_regroupe']-row[metric+'_separe']
   row['cohortes_ameliorees_'+metric]=int((g['delta_'+metric]<0).sum() if metric in ['brier','log_loss','brier_multiclass'] else (g['delta_'+metric]>0).sum())
  rows.append(row)
 return pd.DataFrame(rows)
macro=macro_table(pair,'horizon',metrics)
classes=[];conf=[];support=[];classpred=[]
for (strategy,cohort,model),g in pred.groupby(['strategy','cohort','model'],sort=False):
 for cut,labels in CLASSES.items():
  horizons=[12,24] if cut=='12/24' else [6,12,18,24];ss=g[[f'survival_{h}' for h in horizons]].to_numpy();prob=np.column_stack([1-ss[:,0],ss[:,:-1]-ss[:,1:],ss[:,-1]])
  assert (prob>=-1e-12).all();prob=np.maximum(prob,0);np.testing.assert_allclose(prob.sum(axis=1),1,atol=1e-12)
  known=g.event.astype(bool)&g.time.le(24)|g.time.ge(24);death=g.event.astype(bool)&g.time.le(24);obs=np.full(len(g),-1,int);obs[death]=np.searchsorted(horizons,g.loc[death,'time'],side='left');obs[known&~death]=len(labels)-1
  chosen=prob.argmax(axis=1);y=obs[known];pr=chosen[known];q=prob[known];cm=confusion_matrix(y,pr,labels=range(len(labels)));recall=np.divide(np.diag(cm),cm.sum(axis=1),out=np.full(len(labels),np.nan),where=cm.sum(axis=1)>0)
  base=dict(strategy=strategy,cohort=cohort,model=model,label=LABELS[model],cut=cut,n=len(g),evaluables=int(known.sum()),indetermines=int((~known).sum()))
  balanced=float(np.mean(recall));classes.append(dict(base,accuracy=float((y==pr).mean()),balanced_accuracy=balanced,balanced_adjusted=(balanced-1/len(labels))/(1-1/len(labels)),macro_f1=float(f1_score(y,pr,labels=range(len(labels)),average='macro',zero_division=0)) if np.isfinite(recall).all() else np.nan,log_loss=float(log_loss(y,q,labels=range(len(labels)))),brier_multiclass=float(np.mean(np.sum((q-np.eye(len(labels))[y])**2,axis=1)))))
  for i,ob in enumerate(labels):
   for j,prname in enumerate(labels):conf.append(dict(strategy=strategy,cohort=cohort,model=model,cut=cut,observed=ob,predicted=prname,n=int(cm[i,j])))
  cf=g[['ID','cohort','model','strategy','fold']].copy();cf['cut']=cut;cf['observed_class']=obs;cf['predicted_class']=chosen
  for j in range(len(labels)):cf[f'probability_{j}']=prob[:,j]
  classpred.append(cf)
  if strategy=='Séparé' and model==MODELS[0]:
   support.extend({'cohort':cohort,'cut':cut,'class':label,'n':int((obs==i).sum())} for i,label in enumerate(labels));support.append({'cohort':cohort,'cut':cut,'class':'Indéterminée','n':int((~known).sum())})
classes=pd.DataFrame(classes);classmetrics=['accuracy','balanced_accuracy','balanced_adjusted','macro_f1','log_loss','brier_multiclass'];classpair=paired(classes,['cohort','model','label','cut','n','evaluables','indetermines'],classmetrics);classmacro=macro_table(classpair,'cut',classmetrics)
frames={'predictions':pred,'metrics_par_pli':met,'metrics_par_cohorte':summary,'comparaison_appariee_horizons':pair,'comparaison_macro_horizons':macro,'metrics_classes':classes,'comparaison_appariee_classes':classpair,'comparaison_macro_classes':classmacro,'matrices_confusion':pd.DataFrame(conf),'effectifs_classes':pd.DataFrame(support),'predictions_classes':pd.concat(classpred,ignore_index=True),'choix_parametres':pd.DataFrame(choices),'incidents':pd.DataFrame(errors),'tuning':pd.DataFrame(tuning),'audit_plis':pd.DataFrame(audit)}
for name,frame in frames.items():frame.to_csv(OUT/(name+'.csv'),index=False,encoding='utf-8-sig')
def records(frame):return json.loads(frame.to_json(orient='records',force_ascii=False))
payload={name:records(frames[name]) for name in ['comparaison_macro_horizons','comparaison_appariee_horizons','comparaison_macro_classes','comparaison_appariee_classes','effectifs_classes','matrices_confusion']};payload.update(labels=LABELS,classes=CLASSES,models=MODELS,cohorts=COHORTS)
(OUT/'resultats.json').write_text(json.dumps(payload,ensure_ascii=False,allow_nan=False),encoding='utf-8')
assert len(pred)==2*912*11 and len(summary)==2*4*11*4 and len(classes)==2*4*11*2
verification={'n_patients':912,'n_proteins_initial':3597,'n_predictions':len(pred),'models':11,'paired_horizon_rows':len(pair),'paired_class_rows':len(classpair),'all_five_folds':True,'identical_test_ids_and_folds':True,'one_prediction_per_patient_and_strategy':True,'sum_class_probabilities_one':True,'incidents':len(errors),'outer_errors':[e for e in errors if e['stage']=='outer'],'metric_errors':[e for e in errors if e['stage']=='metric'],'solver':json.loads((OUT/'solver_verification.json').read_text()),'manifest':manifest}
(OUT/'verification.json').write_text(json.dumps(verification,ensure_ascii=False,indent=2),encoding='utf-8');print('COMPLETE',len(pred),'prédictions',len(pair),'comparaisons horizons',len(classpair),'comparaisons classes',flush=True)
