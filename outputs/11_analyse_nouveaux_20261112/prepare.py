"""Read-only source loading; explicit specimen selection and outcome hypotheses."""
from pathlib import Path
import re,json,hashlib
import numpy as np
import pandas as pd

ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
HERE=Path(__file__).parent
OUT=HERE/'results'; OUT.mkdir(exist_ok=True)
NEW=ROOT/'nouvelles données'
def source(pattern):return next(NEW.rglob(pattern))
def save(df,name):df.to_csv(OUT/name,index=False,encoding='utf-8-sig')
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def standard(c,age,sex,eln):
 z=pd.DataFrame(index=c.index)
 z['age']=pd.to_numeric(c[age],errors='coerce')
 z['sex']=c[sex].str.lower().replace({'female':'f','male':'m'})
 z['eln']=c[eln].astype('string').str.strip().fillna('Missing')
 z['age_group']=pd.cut(z.age,[-np.inf,40,60,np.inf],right=False,labels=['<40','40-59','>=60']).astype('string').fillna('Missing')
 return z
def beat():
 c=pd.read_excel(source('PNNL_clinical*.xlsx'),sheet_name='Summary');c.columns=c.columns.str.strip()
 p=pd.read_csv(source('global_beataml*.csv'),index_col=0).T
 assert p.index.is_unique and p.columns.is_unique and c.patientId.is_unique and c.labId.is_unique
 a=c[['patientId','labId','dxAtSpecimenAcquisition','initialDiagnosisSpecimen','overallSurvival','vitalStatus']].copy()
 a['proteome_available']=a.labId.isin(p.index)
 a['eligible_diagnosis']=a.dxAtSpecimenAcquisition.eq('ACUTE MYELOID LEUKAEMIA (AML) AND RELATED PRECURSOR NEOPLASMS')
 a['initial_sample']=a.initialDiagnosisSpecimen.eq(1)
 a['positive_time']=a.overallSurvival.gt(0)
 a['documented_status']=a.vitalStatus.isin(['Dead','Alive','Unknown'])
 a['included']=a[['proteome_available','eligible_diagnosis','initial_sample','positive_time','documented_status']].all(axis=1)
 save(a,'beataml_inclusions.csv')
 raw=c.loc[a.included].set_index('labId'); z=standard(raw,'ageAtDiagnosis','gender','ELN2017')
 z['patient_id']=raw.patientId.astype(str);z['time']=raw.overallSurvival/30.4375;z['event']=raw.vitalStatus.eq('Dead')
 z['lost_followup']=raw.vitalStatus.eq('Unknown');z['specimen_type']=raw.specimenType
 p=p.loc[z.index].astype(float);z.index.name='ID';p.index.name='ID'
 assert z.patient_id.is_unique and z.time.gt(0).all()
 return p,z
def cptac():
 path=source('43018*.xlsx')
 c=pd.read_excel(path,sheet_name='Table1').dropna(how='all').set_index('Case_ID');c=c[c.index.notna()]
 m=pd.read_excel(path,sheet_name='Table5').dropna(how='all');m=m[m.Case_ID.notna()].copy()
 m['case']=m.Case_ID.str.replace('.','-',regex=False)
 m['stem']=m.apply(lambda r:'_'.join(sorted(str(r[k]).replace('.','-') for k in ['Aliquot.1','Aliquot.2'] if pd.notna(r[k]))),axis=1)
 raw=pd.read_csv(source('CPTAC3*.tsv'),sep='\t');raw=raw[~raw.Gene.isin(['Mean','Median','StdDev'])].set_index('Gene')
 cols=[x for x in raw.columns if x.endswith(' Log Ratio') and not x.endswith(' Unshared Log Ratio')]
 mapping=[]
 for i,col in enumerate(cols):
  stem='_'.join(sorted(re.sub(r'\.\d+$','',col.removesuffix(' Log Ratio')).split('_')))
  if stem.startswith('POOL'):continue
  # Source is 13 consecutive TMT18 plexes: 17 sample channels each (reference omitted).
  plex=i//17+1
  hits=m[m.stem.eq(stem)&m.Plex.eq(plex)]
  if len(hits)==0:
   case=re.findall(r'C3[NL]-\d{5}',col)[0]
   fallback=m[m['case'].eq(case)&m.Plex.eq(plex)]
   if len(fallback)!=1:raise ValueError(f'Unmatched aliquot/plex and case/plex: {col}')
   r=fallback.iloc[0]
   mapping.append({'column':col,'meta_row':int(fallback.index[0]),'case':case,'plex':plex,'type':r.Type,'ms_use':False,'mapping_unique':False,'note':'Aliquot disagreement with Table5: excluded; case/plex match only','missing_fraction':float(raw[col].isna().mean())})
   continue
  if hits['case'].nunique()!=1 or hits.Type.nunique()!=1:raise ValueError('Ambiguous case or tissue')
  r=hits.iloc[0];unique=len(hits)==1
  mapping.append({'column':col,'meta_row':int(hits.index[0]) if unique else None,'case':r['case'],'plex':plex,'type':r.Type,'ms_use':bool(r['MS.Use']) if unique else False, 'mapping_unique':unique,'note':r.Note if unique else 'Aliquots repeated within same plex: both columns excluded; channel correspondence unresolved','missing_fraction':float(raw[col].isna().mean())})
 a=pd.DataFrame(mapping)
 assert len(a)==len(m) and a.loc[a.mapping_unique,'meta_row'].is_unique
 a['duplicate_case_excluded']=a['case'].eq('C3L-04764')
 a['usable']=a.ms_use&~a.duplicate_case_excluded
 a['tissue_priority']=a.type.map({'bone marrow':0,'peripheral blood':1})
 assert a.tissue_priority.notna().all()
 selected=a[a.usable].sort_values(['case','tissue_priority','missing_fraction','column']).drop_duplicates('case')
 a['selected_specimen']=a.column.isin(selected.column);save(a,'cptac_correspondance_echantillons.csv')
 p=raw[selected.column].T;p.index=selected['case'].to_numpy();p.index.name='ID';p=p.sort_index().astype(float)
 z=standard(c.loc[p.index],'Age','Sex','ELN_classification');z.index.name='ID';z['patient_id']=z.index
 z['time']=pd.to_numeric(c.loc[z.index,'Days to last contact or death'])/30.4375
 z['event']=c.loc[z.index,'Status'].eq('Deceased');z['lost_followup']=False
 z['alternative_time']=pd.to_numeric(c.loc[z.index,'Death']).where(z.event,z.time*30.4375)/30.4375
 z['specimen_type']=selected.set_index('case').loc[z.index,'type']
 z['plex']=selected.set_index('case').loc[z.index,'plex']
 z['duration_discordant']=z.event&~np.isclose(z.time,z.alternative_time,equal_nan=True)
 z['included']=z.time.gt(0)&z.time.notna()
 save(z.reset_index(),'cptac_inclusions_et_durees.csv')
 z=z[z.included].drop(columns='included');p=p.loc[z.index]
 assert z.index.is_unique and z.time.gt(0).all()
 return p,z
def prepare():
 import joblib
 datasets={}
 for name,fn in [('BeatAML',beat),('CPTAC',cptac)]:
  p,c=fn();assert p.index.equals(c.index)
  datasets[name]=(p,c);save(c.reset_index(),name.lower()+'_clinique_preparee.csv')
  save(pd.DataFrame({'gene':p.columns,'n_observed':p.notna().sum().values,'missing_fraction':p.isna().mean().values}),name.lower()+'_qualite_proteines.csv')
  print(name,len(c),'events',int(c.event.sum()),'proteins',p.shape[1],'ELN',c.eln.value_counts().to_dict(),flush=True)
 joblib.dump(datasets,OUT/'prepared.joblib')
 paths=[source(x) for x in ['PNNL_clinical*.xlsx','global_beataml*.csv','43018*.xlsx','CPTAC3*.tsv']]
 (OUT/'sources.json').write_text(json.dumps({str(p.relative_to(ROOT)):digest(p) for p in paths},indent=2),encoding='utf-8')
 return datasets
if __name__=='__main__':prepare()
