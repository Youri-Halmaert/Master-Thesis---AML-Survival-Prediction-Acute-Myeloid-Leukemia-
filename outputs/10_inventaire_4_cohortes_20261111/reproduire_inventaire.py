from pathlib import Path
import pandas as pd, numpy as np, re, json, hashlib
R=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
O=Path(__file__).parent;O.mkdir(exist_ok=True)
def file(pattern):
 for folder in ['données allemandes','données chinoises','nouvelles données']:
  matches=list((R/folder).rglob(pattern))
  if matches:return matches[0]
 raise FileNotFoundError(pattern)
def xl(pattern,sheet,header=0):
 d=pd.read_excel(file(pattern),sheet_name=sheet,header=header).dropna(how='all').dropna(axis=1,how='all');d.columns=d.columns.astype(str).str.strip();return d
def counts(s):return {str(k):int(v) for k,v in s.fillna('Manquant').value_counts().items()}
mat=[]; subs=[]; quality=[]; clinical=[]
def summarize(label,d,idcol,age,sex,eln,time,status,dead,alive,unit):
 t=pd.to_numeric(d[time],errors='coerce');e=d[status].eq(dead);c=d[status].eq(alive);known=e|c
 a=pd.to_numeric(d[age],errors='coerce'); g=d[eln].astype('string').str.strip().fillna('Manquant');s=d[sex].astype('string').str.strip().fillna('Manquant')
 rec={'cohorte':label,'n_patients':len(d),'identifiants_uniques':d[idcol].nunique(),'deces':int(e.sum()),'censure_statut_connu':int(c.sum()),'statut_autre_ou_manquant':int((~known).sum()),'duree_manquante':int(t.isna().sum()),'duree_nulle':int(t.eq(0).sum()),'duree_negative':int(t.lt(0).sum()),'os_positive_statut_connu':int((t.gt(0)&known).sum()),'unite':unit,'age_manquant':int(a.isna().sum()),'age_min':float(a.min()),'age_median':float(a.median()),'age_max':float(a.max()),'moins_18_ans':int(a.lt(18).sum()),'sexe':counts(s),'eln':counts(g)}
 clinical.append(rec)
 for var,v in [('ELN',g),('Sexe',s)]:
  for group in v.unique():
   mask=v.eq(group);subs.append({'cohorte':label,'variable':var,'groupe':group,'n':int(mask.sum()),'deces':int((mask&e).sum()),'censure_statut_connu':int((mask&c).sum()),'statut_autre_ou_manquant':int((mask&~known).sum()),'os_positive_statut_connu':int((mask&t.gt(0)&known).sum())})
 for col in d:
  quality.append({'cohorte':label,'variable':col,'n':len(d),'n_manquants':int(d[col].isna().sum()),'n_distincts':int(d[col].nunique())})
 print('CLINICAL',json.dumps(rec,ensure_ascii=False),flush=True)
def matrix(label,d,cols,key,source,sheet):
 x=d[cols].apply(pd.to_numeric,errors='coerce');invalid=d[cols].notna()&x.isna()
 rec={'cohorte':label,'source':str(source.relative_to(R)),'feuille':sheet,'lignes_proteiques':len(d),'mesures':len(cols),'identifiants_dupliques':int(d[key].duplicated().sum()),'identifiants_manquants':int(d[key].isna().sum()),'cellules_manquantes':int(x.isna().sum().sum()),'cellules_total':x.size,'pct_manquant':float(x.isna().to_numpy().mean()*100),'valeurs_non_numeriques':int(invalid.sum().sum()),'valeurs_infinies':int(np.isinf(x.to_numpy(dtype=float)).sum()),'lignes_entierement_manquantes':int(x.isna().all(axis=1).sum())}
 mat.append(rec);print('MATRIX',json.dumps(rec,ensure_ascii=False),flush=True)
for label,pattern,eln in [('Allemagne découverte','Data S1 Discovery Cohort.xlsx','ELN2017'),('Allemagne validation','Data S3 Validation Cohort.xlsx','ELN')]:
 d=xl(pattern,'Clinical Characteristics');summarize(label,d,'ID','Age at Diagnosis [Years]','Sex',eln,'OS [months]','Death Event',1,0,'mois')
 for sheet in (['Unimputed Proteome','Imputed Proteome'] if 'S1' in pattern else ['Imputed Proteome']):
  p=xl(pattern,sheet)
  if 'S1' in pattern: cols=list(d.ID);key='PG.ProteinAccessions';p=p.iloc[1:]
  else:
   cols=list(p.columns[:75]);assert list(p.iloc[0,:75])==list(d.ID);p=p.iloc[1:];key='Protein IDs'
  matrix(label,p,cols,key,file(pattern),sheet)
d=xl('blood_bld-2024-027692-mmc2.xlsx','Sheet1',1)
summarize('Chine',d,'Sample_ID','Age','Sex','ELN_risk_2017','OS','OS_status',1,0,'jours (protocole local)')
p=pd.read_csv(file('Protein_abundance*.csv'));cols=list(p.columns[2:]);assert set(cols)==set(d.Sample_ID);matrix('Chine',p,cols,'PG.ProteinGroups',file('Protein_abundance*.csv'),'CSV')
d=xl('PNNL_clinical*.xlsx','Summary');p=pd.read_csv(file('global_beataml*.csv'));cols=list(p.columns[1:]);d=d[d.labId.isin(cols)].copy();assert len(d)==len(cols)==d.patientId.nunique()
summarize('BeatAML avec protéome',d,'patientId','ageAtDiagnosis','gender','ELN2017','overallSurvival','vitalStatus','Dead','Alive','jours')
matrix('BeatAML',p,cols,p.columns[0],file('global_beataml*.csv'),'CSV')
print('BEAT details',json.dumps({'initial_diagnosis':counts(d.initialDiagnosisSpecimen),'diagnosis':counts(d.dxAtSpecimenAcquisition),'specimenGroups':counts(d.specimenGroups),'unknown_time':d.loc[d.vitalStatus.eq('Unknown'),'overallSurvival'].tolist(),'zero_status':counts(d.loc[d.overallSurvival.eq(0),'vitalStatus']),'initial_diag_eln_known':int((d.initialDiagnosisSpecimen.eq(1)&d.ELN2017.str.strip().isin(['Favorable','Intermediate','Adverse'])).sum())},ensure_ascii=False),flush=True)
p=pd.read_csv(file('CPTAC3*.tsv'),sep='\t');p=p[~p.Gene.isin(['Mean','Median','StdDev'])].copy()
cols=[c for c in p if c.endswith(' Log Ratio') and not c.endswith(' Unshared Log Ratio') and not c.startswith('POOL.')]
ids=[re.findall(r'C3[NL]-\d{5}',c) for c in cols];assert all(len(set(i))==1 for i in ids);cases=[i[0] for i in ids]
d=xl('43018_2026_1175_MOESM3_ESM.xlsx','Table1');d=d[d.Case_ID.isin(cases)]
summarize('CPTAC avec protéome',d,'Case_ID','Age','Sex','ELN_classification','Days to last contact or death','Status','Deceased','Living','jours')
matrix('CPTAC hors POOL et lignes statistiques',p,cols,'Gene',file('CPTAC3*.tsv'),'TSV / Log Ratio')
print('CPTAC details',json.dumps({'samples':len(cols),'cases':len(set(cases)),'replicate_distribution':pd.Series(cases).value_counts().value_counts().to_dict(),'zero_status':counts(d.loc[d['Days to last contact or death'].eq(0),'Status']),'death_equals_time_deceased':bool(d.loc[d.Status.eq('Deceased'),'Death'].eq(d.loc[d.Status.eq('Deceased'),'Days to last contact or death']).all()),'death_missing_living':int(d.loc[d.Status.eq('Living'),'Death'].isna().sum())},ensure_ascii=False),flush=True)
for name,records in [('qualite_proteomes',mat),('effectifs_sous_groupes',subs),('disponibilite_clinique',quality),('comparaison_clinique',clinical)]:
 pd.DataFrame(records).to_csv(O/(name+'.csv'),index=False,encoding='utf-8-sig')
(O/'resultats_verifies.json').write_text(json.dumps({'clinique':clinical,'proteomes':mat,'sous_groupes':subs},indent=2,ensure_ascii=False,default=str),encoding='utf-8')
manifest=[]
for folder in ['données allemandes','données chinoises','nouvelles données']:
 for path in (R/folder).rglob('*'):
  if path.is_file() and not path.name.startswith('~$') and 'scalées' not in str(path):
   h=hashlib.sha256()
   with path.open('rb') as f:
    for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
   manifest.append({'fichier':str(path.relative_to(R)),'octets':path.stat().st_size,'sha256':h.hexdigest()})
pd.DataFrame(manifest).to_csv(O/'inventaire_fichiers.csv',index=False,encoding='utf-8-sig')
