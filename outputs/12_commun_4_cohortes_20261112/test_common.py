import unittest
import numpy as np,pandas as pd
from run_common import CommonPreprocessor
class Checks(unittest.TestCase):
 def test_platform_training_and_unlabeled_adaptation(self):
  rng=np.random.default_rng(9);p=pd.DataFrame(rng.normal(size=(50,22)),index=[f'P{i}' for i in range(50)])
  p.loc[p.index[25:]]+=100
  c=pd.DataFrame({'age':60.,'sex':'f','eln':'Favorable','platform':['A']*25+['B']*25,'event':False,'time':10.},index=p.index)
  pre=CommonPreprocessor().fit(p,c);z,_=pre.transform(p,c)
  np.testing.assert_allclose(z['protein'][:25].mean(axis=0),0,atol=1e-12)
  np.testing.assert_allclose(z['protein'][25:].mean(axis=0),0,atol=1e-12)
  target=p.iloc[:20].copy()+200;target.index=['T'+str(i) for i in range(20)];tc=c.iloc[:20].copy();tc.index=target.index;tc.platform='C'
  with self.assertRaises(ValueError):pre.transform(target,tc)
  old=pre.scalers['A'].mean_.copy();one,audit=pre.transform(target,tc,adapt=True)
  tc.event=True;tc.time=999
  two,_=pre.transform(target,tc,adapt=True)
  np.testing.assert_array_equal(one['protein'],two['protein']);np.testing.assert_array_equal(old,pre.scalers['A'].mean_)
  self.assertFalse(audit[0]['outcomes_used']);self.assertTrue(set(pre.training_ids).isdisjoint(target.index))
if __name__=='__main__':unittest.main()
