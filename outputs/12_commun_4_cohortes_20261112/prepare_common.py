"""Conservative exact-symbol panel; German pooled matrix requires both German subcohorts."""
from pathlib import Path
import hashlib,json,sys
import pandas as pd,numpy as np,joblib
ROOT=Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
HERE=Path(__file__).parent;OUT=HERE/'results';OUT.mkdir(exist_ok=True)
NEW=ROOT/'outputs/11_analyse_nouveaux_20261112'
def csv(d,n):d.to_csv(OUT/n,index=False,encoding='utf-8-sig')
def clinical(raw,cohort,platform):
 c=pd.DataFrame(index=raw.index)
 c['age']=pd.to_numeric(raw['Age at Diagnosis [Years]'],errors='raise');c['sex']=raw.Sex.str.lower()
 c['eln']=raw.ELN2017.astype('string').str.strip().fillna('Missing')
 c['time']=pd.to_numeric(raw['OS [months]'],errors='raise');c['event']=raw['Death Event'].astype(bool)
 c['cohort']=cohort;c['platform']=platform;c['lost_followup']=False
 c['age_group']=pd.cut(c.age,[-np.inf,40,60,np.inf],right=False,labels=['<40','40-59','>=60']).astype('string').fillna('Missing')
 return c
def unique_gene_rows(symbols):
 s=symbols.astype('string').str.strip()
 valid=s.str.fullmatch(r'[A-Za-z0-9_-]+',na=False)&~s.duplicated(keep=False)
 return s[valid]
def main():
 gsrc=ROOT/'outputs/04_impute_sexe_remission_validation'
 g=joblib.load(gsrc/'prepared.joblib');p1=g['proteins'];p2=g['target_proteins']
 v=pd.read_csv(gsrc/'clinique_validation_evaluation.csv',index_col='ID').loc[p2.index]
 c1=clinical(g['clinical'],'Allemagne','Allemagne_decouverte');c2=clinical(v,'Allemagne','Allemagne_validation')
 pg=pd.concat([p1,p2]);cg=pd.concat([c1,c2]).loc[pg.index]
 folder=ROOT/'données chinoises';a=pd.read_csv(folder/'Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv')
 genes=unique_gene_rows(a['PG.Genes']);a['normalized_gene']=a['PG.Genes'].astype('string').str.strip()
 chin=folder/'blood_bld-2024-027692-mmc2.xlsx';r=pd.read_excel(chin,header=1).set_index('Sample_ID')
 pc=a.loc[genes.index,r.index].T.astype(float);pc.columns=genes.values
 r=r.rename(columns={'Age':'Age at Diagnosis [Years]','ELN_risk_2017':'ELN2017'});r['OS [months]']=r.OS/30.4375;r['Death Event']=r.OS_status
 cc=clinical(r,'Chine','Chine')
 new=joblib.load(NEW/'results/prepared.joblib')
 data={'Allemagne':(pg,cg),'Chine':(pc,cc)}
 maps={'Allemagne':pd.Series(pg.columns,index=pg.columns),'Chine':pd.Series(a.loc[genes.index,'PG.ProteinGroups'].values,index=genes.values)}
 for name,(p,c) in new.items():
  c=c.copy();c['cohort']=name;c['platform']=name
  valid=unique_gene_rows(pd.Series(p.columns,index=p.columns));p=p.loc[:,valid.index].copy();p.columns=valid.values
  data[name]=(p,c);maps[name]=pd.Series(valid.index,index=valid.values)
 common=sorted(set.intersection(*(set(p.columns) for p,c in data.values())))
 if len(common)<100:raise ValueError('Unexpectedly small panel; inspect identifiers')
 counts=[];mapping=pd.DataFrame({'gene':common})
 for name,(p,c) in data.items():
  p=p[common].copy();assert p.index.equals(c.index)
  oldids=c.index.astype(str);c=c.copy();c['source_id']=oldids;c.index=pd.Index([name+'::'+x for x in oldids],name='ID');p.index=c.index
  c['patient_id']=c.index
  data[name]=(p,c)
  mapping[name+'_source_identifier']=[maps[name][g] for g in common]
  counts.append({'cohort':name,'patients':len(c),'events':int(c.event.sum()),'common_features':len(common),'missing_pct':float(p.isna().to_numpy().mean()*100),'all_missing_features':int(p.isna().all().sum())})
 csv(mapping,'proteines_communes_correspondances.csv');csv(pd.DataFrame(counts),'effectifs_panel_commun.csv')
 excluded=a.loc[~a.index.isin(genes.index),['PG.ProteinGroups','PG.Genes']].copy();csv(excluded,'chine_annotations_ambigues_ou_dupliquees.csv')
 joblib.dump(data,OUT/'common_prepared.joblib',compress=3)
 files=[gsrc/'prepared.joblib',gsrc/'correspondance_proteines.csv',gsrc/'clinique_validation_evaluation.csv',chin,folder/'Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv',NEW/'results/prepared.joblib']
 (OUT/'sources.json').write_text(json.dumps({str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},indent=2),encoding='utf-8')
 print(pd.DataFrame(counts).to_string(index=False));print('Common exact-symbol genes:',len(common))
if __name__=='__main__':main()
