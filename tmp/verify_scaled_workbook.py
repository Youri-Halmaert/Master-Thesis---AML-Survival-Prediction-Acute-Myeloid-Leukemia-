from pathlib import Path
import json,hashlib
import openpyxl
import numpy as np
root=Path(__file__).resolve().parents[1]
p=json.loads((root/'tmp/scaled_payload.json').read_text(encoding='utf8'))
dest=root/'données allemandes/données scalées/Allemagne_decouverte_proteome_standardise.xlsx'
wb=openpyxl.load_workbook(dest,read_only=True,data_only=True)
for name,key,offset in [('Proteome standardise','scaled',7),('Proteome impute log2','raw',4)]:
    rows=list(wb[name].values); expected=p[key]
    assert len(rows)==len(expected)
    assert list(rows[0])==expected[0]
    for actual,target in zip(rows[1:],expected[1:]):
        assert list(actual[:4])==target[:4]
    a=np.array([r[offset:] for r in rows[1:]],float)
    b=np.array([r[offset:] for r in expected[1:]],float)
    assert np.isfinite(a).all() and np.allclose(a,b,rtol=1e-12,atol=1e-12)
    if key=='scaled':
        assert np.allclose(a.mean(axis=1),0,atol=1e-10)
        assert np.allclose(a.std(axis=1),1,atol=1e-10)
        assert np.allclose(np.array([r[4:6] for r in rows[1:]],float),np.array([r[4:6] for r in expected[1:]],float))
    print(name,a.shape,'verified')
rows=list(wb['Clinique'].values)
assert list(rows[0])==p['clinical'][0]
assert [r[0] for r in rows[1:]]==p['patients']
for actual,target in zip(rows[1:],p['clinical'][1:]):
    for a,b in zip(actual,target):
        if isinstance(b,dict):assert a.isoformat()==b['date']
        elif isinstance(b,(int,float)):assert abs(a-b)<1e-9
        else:assert a==b
for s in wb:
    for row in s:
        assert not any(c.data_type=='e' for c in row)
assert hashlib.sha256((root/'données allemandes/Data S1 Discovery Cohort.xlsx').read_bytes()).hexdigest()==p['source_sha256']
print('Clinical values, identifiers, cell errors, source integrity verified')
print('File bytes',dest.stat().st_size)
