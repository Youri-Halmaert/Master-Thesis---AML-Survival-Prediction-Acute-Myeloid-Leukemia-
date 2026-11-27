from pathlib import Path
import json, re
import pandas as pd
import numpy as np
import openpyxl

root=Path(__file__).resolve().parents[1]
cn=root/'données chinoises'; de=root/'données allemandes'
out={}
c=pd.read_excel(cn/'blood_bld-2024-027692-mmc2.xlsx',header=1)
p=pd.read_csv(next(cn.glob('*.csv')))
out['cn_clinical']={'shape':c.shape,'duplicate_ids':int(c.Sample_ID.duplicated().sum()),'missing':c.isna().sum().to_dict()}
for col in c.columns:
    if col in ['Sample_ID','Sample_date']: continue
    if c[col].nunique()<45: out['cn_clinical'][col]=c[col].value_counts(dropna=False).to_dict()
    elif pd.api.types.is_numeric_dtype(c[col]):out['cn_clinical'][col]=c[col].describe().to_dict()
dates=pd.to_datetime(c.Sample_date,errors='coerce')
out['cn_dates']=[str(dates.min()),str(dates.max()),c.loc[dates.isna(),'Sample_date'].astype(str).tolist()]
v=p.iloc[:,2:].apply(pd.to_numeric,errors='raise')
out['cn_proteome']={'shape':p.shape,'missing':int(v.isna().sum().sum()),'quantiles':np.nanquantile(v,[0,.01,.25,.5,.75,.99,1]).tolist(),'zero_fraction':float((v==0).to_numpy().mean()),'duplicate_accessions':int(p.iloc[:,0].duplicated().sum()),'duplicate_gene_strings':int(p.iloc[:,1].duplicated().sum()),'missing_genes':int(p.iloc[:,1].isna().sum()),'ids_match':set(v.columns)==set(c.Sample_ID),'top_values':pd.Series(v.to_numpy().ravel()).value_counts().head(6).to_dict()}
def unique_single(s):
    s=s.dropna().astype(str).str.strip()
    s=s[~s.str.contains(';') & s.ne('')]
    return set(s[~s.duplicated(keep=False)])
sets={'CN':unique_single(p['PG.Genes'])}
allsets={'CN':set(p['PG.Genes'].dropna().astype(str))}
for name,file,sheet,gcol in [('DE1', 'Data S1 Discovery Cohort.xlsx','Unimputed Proteome','PG.Genes'),('DE1_imputed','Data S1 Discovery Cohort.xlsx','Imputed Proteome','PG.Genes'),('DE3','Data S3 Validation Cohort.xlsx','Imputed Proteome','Gene names')]:
    d=pd.read_excel(de/file,sheet_name=sheet)
    d=d.iloc[1:].copy()
    sets[name]=unique_single(d[gcol]); allsets[name]=set(d[gcol].dropna().astype(str))
    n=177 if name.startswith('DE1') else 75
    vals=d.iloc[:,:n].apply(pd.to_numeric,errors='coerce')
    out[name]={'rows':len(d),'single_unique_genes':len(sets[name]),'common_cn_single_unique':len(sets[name]&sets['CN']),'missing_fraction':float(vals.isna().to_numpy().mean()),'quantiles':np.nanquantile(vals,[0,.25,.5,.75,1]).tolist()}
    if name=='DE1':
        good=vals.notna().mean(axis=1)>=.8
        sets['DE1_80pct']=unique_single(d.loc[good,gcol])
    if name!='DE1_imputed':
        cl=pd.read_excel(de/file,sheet_name='Clinical Characteristics').dropna(axis=1,how='all')
        cl.columns=cl.columns.str.strip()
        out[name]['clinical']={'n':len(cl),'deaths':float(cl['Death Event'].sum()),'age':cl['Age at Diagnosis [Years]'].describe().to_dict(),'ELN':cl['ELN2017' if name=='DE1' else 'ELN'].value_counts(dropna=False).to_dict(),'FAB':cl.FAB.value_counts(dropna=False).to_dict(),'missing':cl.isna().sum().to_dict()}
out['overlap']={'CN_single_unique':len(sets['CN']),'three_single_unique':len(sets['CN']&sets['DE1']&sets['DE3']),'three_with_DE1_80pct':len(sets['CN']&sets['DE1_80pct']&sets['DE3']),'three_imputed':len(sets['CN']&sets['DE1_imputed']&sets['DE3'])}
rna=openpyxl.load_workbook(next(cn.glob('Gene*.xlsx')),read_only=True,data_only=True)
s=rna.active; header=next(s.iter_rows(max_row=1,values_only=True)); ids=set(header[2:])
out['rna']={'rows_excluding_header':s.max_row-1,'patients':len(ids),'all_in_clinical':ids<=set(c.Sample_ID),'all_in_proteome':ids<=set(v.columns),'flag_matches':ids==set(c.loc[c.RNA_seq.eq(1),'Sample_ID'])}
out['cn_subgroups']={}
for label,mask in [('non_APL',~c.WHO_classification_2022.eq('PML::RARA')),('SOC',c.Induction_group.eq('SOC'))]:
    sub=c[mask];out['cn_subgroups'][label]={'n':len(sub),'OS_present':int(sub.OS.notna().sum()),'status_counts':sub.OS_status.value_counts(dropna=False).to_dict(),'age_median':float(sub.Age.median())}
dest=root/'tmp/audit_harmonisation.json'
dest.write_text(json.dumps(out,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
print(dest)
print(json.dumps(out,ensure_ascii=False,indent=2,default=str))
