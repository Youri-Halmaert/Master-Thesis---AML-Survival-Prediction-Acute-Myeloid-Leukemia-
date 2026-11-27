import json,math,hashlib
from pathlib import Path
import openpyxl
p=Path(__file__).resolve().parent
d=json.loads((p/'sous_groupes.json').read_text(encoding='utf-8'))
w=openpyxl.load_workbook(p/'Performances_par_sous_groupe.xlsx',data_only=True)
def eq(a,b):
 if b is None:assert a in [None,'n.e.'],(a,b)
 elif isinstance(b,(int,float)):assert isinstance(a,(int,float)) and math.isclose(a,b,abs_tol=1e-9),(a,b)
 else:assert a==b,(a,b)
counts={'survival':0,'remission':0,'horizons':0}
for cohort in ['Allemagne','Chine','BeatAML','CPTAC']:
 current=None
 for row in w[cohort].iter_rows(values_only=True):
  if isinstance(row[0],str):
   hits=[x for x in d['selection'] if x['cohort']==cohort and x['task']=='OS' and row[0]==x['role']+' — '+x['label']]
   if hits:current=hits[0]['model']
  if row[0] not in ['Tous','ELN','Âge','Sexe']:continue
  r=next(x for x in d['survival'] if x['cohorte']==cohort and x['modele']==current and x['variable']==row[0] and x['groupe']==row[1])
  for value,key in zip(row[2:7],['n','deces','cindex','ic95_bas','ic95_haut']):eq(value,r[key])
  for idx,horizon in [(7,12),(8,24)]:
   h=next(x for x in d['horizons'] if x['cohorte']==cohort and x['modele']==current and x['variable']==row[0] and x['groupe']==row[1] and x['horizon_mois']==horizon);eq(row[idx],h['accuracy'])
  counts['survival']+=1
current=None
for row in w['Rémission CR1'].iter_rows(values_only=True):
 if isinstance(row[0],str):
  hits=[x for x in d['selection'] if x['task']=='CR1' and row[0]==x['role']+' — '+x['label']]
  if hits:current=hits[0]['model']
 if row[0] not in ['Tous','ELN','Âge','Sexe']:continue
 r=next(x for x in d['remission'] if x['modele']==current and x['variable']==row[0] and x['groupe']==row[1])
 for value,key in zip(row[2:14],['n','cr1','non_cr1','vp','vn','fp','fn','accuracy','balanced_accuracy','sensibilite','specificite','auc']):eq(value,r[key])
 counts['remission']+=1
for row in w['Erreurs survie'].iter_rows(min_row=7,max_row=454,values_only=True):
 r=next(x for x in d['horizons'] if x['cohorte']==row[0] and x['libelle']==row[1] and x['variable']==row[2] and x['groupe']==row[3] and x['horizon_mois']==row[4])
 for value,key in zip(row[5:18],['n','n_evaluables','n_non_evaluables','deces_horizon','vivants_horizon','vp','vn','fp','fn','accuracy','balanced_accuracy','sensibilite','specificite']):eq(value,r[key])
 counts['horizons']+=1
assert counts=={'survival':224,'remission':60,'horizons':448},counts
assert 'ErreursSurvie' in w['Erreurs survie'].tables
assert w['Erreurs survie'].tables['ErreursSurvie'].autoFilter.ref=='A6:S454'
for sheet in w:
 for row in sheet:
  assert all(c.data_type!='e' for c in row)
manifest=json.loads((p/'verification.json').read_text(encoding='utf-8'))
for rel,digest in manifest['source_sha256'].items():assert hashlib.sha256((Path(d['root'])/rel).read_bytes()).hexdigest()==digest
(p/'verification_classeur.json').write_text(json.dumps({'checked_rows':counts,'all_values_match':True,'sheets':w.sheetnames,'filter_verified':True,'sources_unchanged':True},ensure_ascii=False,indent=2),encoding='utf-8')
print('Verification XLSX complete:',counts)
