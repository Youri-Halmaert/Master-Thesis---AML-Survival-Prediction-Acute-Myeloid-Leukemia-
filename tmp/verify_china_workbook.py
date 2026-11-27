"""Read-only OOXML validation of exported values, filters and frozen panes."""
from pathlib import Path
import json,zipfile,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
file=ROOT/'outputs/01a1a7d1-47c8-7160-bff5-03c7060e68fe/Recapitulatif_modeles_Chine.xlsx'
expected=json.loads((ROOT/'tmp/china_metrics_recap.json').read_text(encoding='utf8'))
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with zipfile.ZipFile(file) as z:
    strings=[]
    if 'xl/sharedStrings.xml' in z.namelist():
        strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    sheets={}
    for i,name in enumerate(['OS','EFS','Remission','Guide'],1):
        tree=ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml'));cells={}
        for cell in tree.findall('.//s:sheetData/s:row/s:c',NS):
            v=cell.find('s:v',NS)
            if cell.get('t')=='s': value=strings[int(v.text)]
            elif cell.get('t')=='inlineStr': value=''.join(cell.find('s:is',NS).itertext())
            elif v is not None: value=float(v.text) if cell.get('t') not in ['str','e'] else v.text
            else: value=None
            cells[cell.get('r')]=value
        sheets[name]=cells
        pane=tree.find('.//s:pane',NS)
        if name!='Guide':
            assert pane.get('xSplit')=='2' and pane.get('ySplit')=='5'
    for name in ['OS','EFS']:
        for r,row in enumerate(expected[name],6):
            assert sheets[name][f'K{r}']==row[10]
            for col,value in zip('GHIJ',row[6:10]):
                actual=sheets[name].get(f'{col}{r}')
                assert (actual is None and value is None) or abs(actual-value)<1e-12,(name,r,col,actual,value)
    for r in range(6,32):
        assert sheets['Remission'][f'F{r}']==0
        for col in 'GHIJKLMNOP': assert sheets['Remission'][f'{col}{r}']=='n.a.'
    tables=[n for n in z.namelist() if n.startswith('xl/tables/') and n.endswith('.xml')]
    assert len(tables)==3
    assert all(ET.fromstring(z.read(n)).find('s:autoFilter',NS) is not None for n in tables)
result={'passed':True,'survival_scores_verified':208,'unavailable_CR1_cells':260,'filtered_tables':3,'sheets':4}
(ROOT/'outputs/09_chine_modeles/workbook_verification.json').write_text(json.dumps(result,indent=2),encoding='utf8')
print(json.dumps(result))
