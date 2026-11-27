from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd,openpyxl
P=Path(__file__).resolve().parent
def read(n):return pd.read_csv(P/(n+'.csv'))
pred=read('predictions_classes');keys=['ID','cohort','model','strategy','fold']
a=pred[pred.cut.eq('12/24')].set_index(keys).sort_index();b=pred[pred.cut.eq('6/12/18/24')].set_index(keys).sort_index()
assert a.index.equals(b.index)
np.testing.assert_allclose(a[['probability_0','probability_1','probability_2']],np.column_stack([b.probability_0+b.probability_1,b.probability_2+b.probability_3,b.probability_4]),atol=1e-12)
np.testing.assert_array_equal(a.observed_class,np.where(b.observed_class.lt(0),-1,b.observed_class//2))
assert (a.predicted_class.to_numpy()==a[['probability_0','probability_1','probability_2']].to_numpy().argmax(axis=1)).all()
for kind,group,metrics in [('horizons','horizon',['brier','auc','uno36','harrell']),('classes','cut',['accuracy','balanced_accuracy','balanced_adjusted','macro_f1','log_loss','brier_multiclass'])]:
 pair=read('comparaison_appariee_'+kind);macro=read('comparaison_macro_'+kind).set_index(['model',group]).sort_index()
 for metric in metrics:
  np.testing.assert_allclose(pair['delta_'+metric],pair[metric+'_regroupe']-pair[metric+'_separe'],atol=1e-12)
  for suffix in ['separe','regroupe']:
   col=metric+'_'+suffix;np.testing.assert_allclose(macro[col],pair.groupby(['model',group])[col].mean().sort_index(),atol=1e-12)
conf=read('matrices_confusion');scores=read('metrics_classes').set_index(['strategy','cohort','model','cut'])
for key,g in conf.groupby(['strategy','cohort','model','cut']):
 r=scores.loc[key];assert g.n.sum()==r.evaluables
 np.testing.assert_allclose(g.loc[g.observed.eq(g.predicted),'n'].sum()/g.n.sum(),r.accuracy,atol=1e-12)
manifest=json.loads((P/'manifest.json').read_text(encoding='utf8'))
assert hashlib.sha256((P/'pooled_analysis.py').read_bytes()).hexdigest()==manifest['code_sha256']
w=openpyxl.load_workbook(P/'Comparaison_separe_regroupe.xlsx',data_only=True)
assert len(w.sheetnames)==7
for s in w:
 for row in s:
  for c in row:assert c.data_type!='e',(s.title,c.coordinate,c.value)
data=json.loads((P/'resultats.json').read_text(encoding='utf8'))
for i,h in enumerate([6,12,18,24]):
 for j,m in enumerate(data['models']):
  r=next(r for r in data['comparaison_macro_horizons'] if r['model']==m and r['horizon']==h)
  row=9+i*15+j
  assert w['Synthèse horizons'].cell(row,1).value==r['label']
  np.testing.assert_allclose([w['Synthèse horizons'].cell(row,c).value for c in range(2,8)],[r[k] for k in ['brier_separe','brier_regroupe','delta_brier','auc_separe','auc_regroupe','delta_auc']],atol=1e-10)
result={'coarsening_probabilities_exact':True,'coarsening_observed_classes_exact':True,'paired_deltas_verified':True,'macro_weights_verified':True,'confusions_verified':True,'code_hash_verified':True,'xlsx_sheets':w.sheetnames,'xlsx_macro_values_verified':True,'xlsx_no_error_cells':True}
(P/'verification_independante.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(result,ensure_ascii=False,indent=2))
