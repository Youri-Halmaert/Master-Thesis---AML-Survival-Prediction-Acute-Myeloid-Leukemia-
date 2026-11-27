import csv, json, hashlib, statistics, sys
from pathlib import Path
from collections import defaultdict

ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
from aml_model_labels import LABELS
sources={}
def read(rel):
 p=ROOT/'outputs'/rel
 sources[rel]=hashlib.sha256(p.read_bytes()).hexdigest()
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(x):return float(x) if x not in (None,'') else None
S=['uno_cindex_36','harrell_cindex','brier_12','brier_24']
R=['auc','average_precision','brier','log_loss','balanced_accuracy','sensitivity_CR1','specificity_no_CR1']
allrows=[]
def add(cohort,protocol,task,model,n,reps,values,folds,source,main=False):
 keys=S if task=='OS' else R
 primary=S[0] if task=='OS' else 'brier'
 assert len(folds)==5*reps,(cohort,protocol,task,model,len(folds))
 assert len({(f.get('repeat','1'),f['fold']) for f in folds})==5*reps
 metrics={k:num(values.get(k)) for k in keys}
 byrep=defaultdict(list)
 for f in folds:byrep[f.get('repeat','1')].append(f)
 means={k:[statistics.mean(num(f[k]) for f in fs) for fs in byrep.values()] for k in keys}
 for k in keys:
  assert metrics[k] is not None and abs(statistics.mean(means[k])-metrics[k])<1e-10,(cohort,model,k)
  if k!='log_loss':assert 0<=metrics[k]<=1
 units=means[primary] if reps>1 else [num(f[primary]) for f in folds]
 allrows.append(dict(cohort=cohort,protocol=protocol,task=task,model=model,label=LABELS.get(model,(model,''))[0],n=n,reps=reps,folds=len(folds),metrics=metrics,
  spread_type='Moyennes des répétitions' if reps>1 else 'Scores des plis',sd=statistics.stdev(units),minimum=min(units),maximum=max(units),source=source,main=main,
  threshold=('Optimisé dans les plis internes' if protocol=='08' and model!='previous_clinical' else 'Fixe à 0,5') if task=='CR1' else '',
  note='Durée OS provisoire' if cohort.startswith('CPTAC') else ''))

for prot,summary,metric in [('06','06_allemagne_pool/comparaison_modeles.csv','06_allemagne_pool/metrics.csv'),('07','07_target_proteins/comparison_summary.csv','07_target_proteins/metrics.csv'),('08','08_optimisation/comparaison_modeles.csv','08_optimisation/metrics.csv')]:
 records=read(summary); fs=read(metric)
 for r in records:
  if r['cohort']!='all' or (prot=='07' and not r['model'].startswith('target_')):continue
  selected=[f for f in fs if f['cohort']=='all' and f['task']==r['task'] and f['model']==r['model']]
  add('Allemagne',prot,'OS' if r['task']=='survival' else 'CR1',r['model'],252,3 if prot=='08' else 1,r,selected,summary,prot=='08')
summary='09_chine_modeles/comparaison_modeles.csv';records=read(summary);fs=read('09_chine_modeles/metrics.csv')
for r in records:
 if r['endpoint']!='OS':continue
 assert r['status']=='ok' and r['completed_folds']==r['expected_folds']
 selected=[f for f in fs if f['endpoint']=='OS' and f['protocol']==r['protocol'] and f['model']==r['model']]
 add('Chine',r['protocol'],'OS',r['model'],374,int(r['repeats']),r,selected,summary,r['protocol']=='08')
for cohort in ['BeatAML','CPTAC','CPTAC_sensitivity']:
 base=f'11_analyse_nouveaux_20261112/results/{cohort}/'
 records=read(base+'resume_modeles.csv');fs=read(base+'metrics.csv')
 mapping=dict(zip(['uno36','harrell','brier12','brier24'],S))
 def remap(r):return {mapping.get(k,k):v for k,v in r.items()}
 fs=[remap(f) for f in fs]
 for r in records:
  assert all(int(r['plis_'+k])==5 for k in mapping)
  add(cohort.replace('_sensitivity',' — durée alternative'),'11','OS',r['model'],int(r['n_predictions']),1,remap(r),[f for f in fs if f['model']==r['model']],base+'resume_modeles.csv',cohort!='CPTAC_sensitivity')

selected=[]
for cohort,task in [('Allemagne','OS'),('Chine','OS'),('BeatAML','OS'),('CPTAC','OS'),('Allemagne','CR1')]:
 rows=[r for r in allrows if r['main'] and r['cohort']==cohort and r['task']==task]
 key='uno_cindex_36' if task=='OS' else 'brier'
 candidates=[r for r in rows if not r['model'].startswith('clinical') and r['model'] not in ['null','previous_clinical','inner_selected']]
 candidates.sort(key=lambda r:((-1 if task=='OS' else 1)*r['metrics'][key],r['model']))
 for rank,r in enumerate(candidates[:4],1):selected.append(dict(r,role=f'Top {rank}'))
 for r in rows:
  if r['model'] in ['clinical','clinical_linear','clinical_forest']:selected.append(dict(r,role='Référence clinique'))
 assert len(candidates)>=4
assert len(selected)==28
availability=[['Allemagne',252,'CR1 binaire','Disponible','Obtention de CR1 ; aucun délai prédit dans ces résultats.'],['Chine',374,'Rémission','Non disponible','Pas de cible CR1 dans les fichiers analysés ; EFS distincte.'],['BeatAML',127,'Rémission','Non évaluée','Champs de réponse présents ; cible à définir et modèles à entraîner.'],['CPTAC',159,'Rémission','Non disponible','Pas de cible de rémission dans la table clinique inventoriée.']]
data={'selected':selected,'all':allrows,'availability':availability,'sources':sources,'root':str(ROOT)}
(OUT/'recap_data.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
for task,name in [('OS','survie_selection.csv'),('CR1','remission_selection.csv')]:
 rows=[r for r in selected if r['task']==task];keys=S if task=='OS' else R
 cols=['cohort','role','label','protocol','n','reps']+keys+['sd','minimum','maximum','spread_type','threshold','note','source']
 with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
  for r in rows:w.writerow({k:{**r,**r['metrics']}.get(k) for k in cols})
(OUT/'verification.json').write_text(json.dumps({'models_audited':len(allrows),'selected':len(selected),'mean_checks':'All metrics reproduce fold means then repeat means within 1e-10','fold_checks':'5 folds per repetition, no duplicate fold keys','sources_sha256':sources},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'models_audited':len(allrows),'selected':len(selected),'winners':[{k:r[k] for k in ['cohort','task','label','metrics']} for r in selected if r['role']=='Top 1']},ensure_ascii=False))
