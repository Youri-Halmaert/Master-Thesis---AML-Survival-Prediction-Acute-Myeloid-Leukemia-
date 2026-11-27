from pathlib import Path
import hashlib,json,datetime
import pandas as pd
import numpy as np

root=Path(__file__).resolve().parents[1]
source=root/'données allemandes/Data S1 Discovery Cohort.xlsx'
raw=pd.read_excel(source,sheet_name='Imputed Proteome').iloc[1:].reset_index(drop=True)
annotations=['PG.ProteinAccessions','PG.Genes','PG.UniProtIds','PG.ProteinNames']
ids=[c for c in raw.columns if c not in annotations]
x=raw[ids].apply(pd.to_numeric,errors='raise').to_numpy(float)
assert x.shape==(5207,177) and np.isfinite(x).all()
assert raw[annotations[0]].is_unique
mu=x.mean(axis=1); sd=x.std(axis=1,ddof=0); constant=sd==0
z=(x-mu[:,None])/np.where(constant,1,sd)[:,None]
assert np.allclose(z.mean(axis=1),0,atol=1e-10)
assert np.allclose(z.std(axis=1)[~constant],1,atol=1e-10)
clinical=pd.read_excel(source,sheet_name='Clinical Characteristics')
assert clinical.ID.is_unique and set(clinical.ID)==set(ids)
clinical=clinical.set_index('ID').loc[ids].reset_index()
def clean(v):
    if pd.isna(v):return None
    if isinstance(v,(datetime.datetime,pd.Timestamp)):return {'date':v.isoformat()}
    return v.item() if isinstance(v,np.generic) else v
def rows(df):return [[clean(v) for v in r] for r in df.itertuples(index=False,name=None)]
a=rows(raw[annotations])
payload={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'patients':ids,'n_proteins':len(raw),'n_constants':int(constant.sum()),
 'scaled':[['PG.ProteinAccessions','PG.Genes','PG.UniProtIds','PG.ProteinNames','Moyenne log2','Ecart-type log2 (ddof=0)','Proteine constante',*ids]]+[a[i]+[float(mu[i]),float(sd[i]),int(constant[i])]+z[i].tolist() for i in range(len(raw))],
 'raw':[[*annotations,*ids]]+[a[i]+x[i].tolist() for i in range(len(raw))],
 'clinical':[clinical.columns.tolist(),*rows(clinical)]}
(root/'tmp/scaled_payload.json').write_text(json.dumps(payload,ensure_ascii=False,allow_nan=False),encoding='utf-8')
print(json.dumps({'patients':len(ids),'proteins':len(raw),'constant':int(constant.sum()),'z_min':float(z.min()),'z_max':float(z.max())}))
