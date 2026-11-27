from pathlib import Path
import json,hashlib,math
import numpy as np,pandas as pd,openpyxl
p=Path(__file__).resolve().parent;d=json.loads((p/'resultats.json').read_text(encoding='utf-8'))
v=json.loads((p/'verification.json').read_text(encoding='utf-8'))
for file,digest in v['source_sha256'].items():assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==digest
pred=pd.read_csv(p/'predictions_horizons.csv');ss=pred[[f'survival_{t}' for t in [6,12,18,24]]].to_numpy();pp=pred[[f'class_probability_{j}' for j in range(5)]].to_numpy()
np.testing.assert_allclose(pp,np.column_stack([1-ss[:,0],ss[:,:-1]-ss[:,1:],ss[:,-1]]),atol=1e-12)
np.testing.assert_allclose(pp.sum(axis=1),1,atol=1e-12);assert (pp>=0).all();assert (np.diff(ss,axis=1)<=1e-12).all()
assert len(pred)==12698 and len(d['horizons'])==88 and len(d['classes'])==22
assert not pred.duplicated(['cohorte','modele','repeat','ID']).any()
w=openpyxl.load_workbook(p/'Survie_horizons_et_categories.xlsx',data_only=True)
def eq(a,b):
 if b is None:assert a in [None,'n.e.']
 elif isinstance(b,(int,float)):assert isinstance(a,(int,float)) and math.isclose(a,b,abs_tol=1e-9),(a,b)
 else:assert a==b,(a,b)
for row in w['Détail horizons'].iter_rows(min_row=7,max_row=94,values_only=True):
 r=next(x for x in d['horizons'] if x['cohorte']==row[0] and x['libelle']==row[1] and x['horizon']==row[2])
 for a,key in zip(row[3:19],['n','evaluables','non_evaluables','deces','vivants','vp','vn','fp','fn','accuracy','balanced_accuracy','sensitivity','specificity','brier_ipcw','auc_ipcw','brier_ipcw_sd']):eq(a,r[key])
 assert abs(r['vp']+r['vn']+r['fp']+r['fn']-r['evaluables'])<1e-8
 assert r['evaluables']+r['non_evaluables']==r['n']
 assert r['brier_ipcw_plis_valides']==r['auc_ipcw_plis_valides']==r['plis_attendus']
checked=0;cohort=None
for row in w['Classes de durée'].iter_rows(values_only=True):
 if row[0] in ['Allemagne','Chine','BeatAML','CPTAC — durée provisoire'] and row[1] is None:cohort=row[0].split(' — ')[0]
 if row[0] not in ['Top 1','Top 2','Top 3','Top 4','Référence clinique']:continue
 r=next(x for x in d['classes'] if x['cohorte']==cohort and x['libelle']==row[1])
 for a,key in zip(row[2:10],['n','evaluables','non_evaluables','accuracy','balanced_accuracy_5','macro_f1_5','log_loss','brier_multiclass']):eq(a,r[key])
 checked+=1
assert checked==22
for sel in d['selection']:
 rs=pd.read_csv(p/'classes_confusions.csv');rs=rs[(rs.cohorte==sel['cohort'])&(rs.modele==sel['model'])]
 expected=next(x for x in d['classes'] if x['cohorte']==sel['cohort'] and x['modele']==sel['model'])
 assert abs(rs.n.sum()-expected['evaluables'])<1e-9
 assert abs(rs.loc[rs.observed==rs.predicted,'n'].sum()/rs.n.sum()-expected['accuracy'])<1e-9
for sh in w:
 for row in sh:
  assert all(c.data_type!='e' for c in row)
assert w['Détail horizons'].tables['ScoresHorizons'].autoFilter.ref=='A6:T94'
codefiles=[p/'run_horizons.py',p/'prepare_confusions.py',p/'build_horizons.mjs',p/'verify_horizons.py']+[Path(d['root'])/'src'/x for x in ['aml_optimisation.py','aml_china_models.py','aml_pool.py','aml_imputed_validation.py']]+[Path(d['root'])/'outputs/11_analyse_nouveaux_20261112/model.py']
result={'source_files_unchanged':True,'class_probabilities_verified':True,'xlsx_horizon_rows_verified':88,'xlsx_class_rows_verified':22,'confusion_totals_verified':True,'xlsx_error_cells':0,'code_sha256':{str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in codefiles}}
(p/'verification_livrables.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8');print('Vérifications terminées : 88 horizons, 22 comparaisons de classes, 12 698 prédictions.')
