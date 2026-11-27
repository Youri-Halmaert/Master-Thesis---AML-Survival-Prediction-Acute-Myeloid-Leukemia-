import unittest
import numpy as np
import pandas as pd
from model import Preprocessor,capped
from sksurv.util import Surv

class PipelineChecks(unittest.TestCase):
 def test_train_only_imputation_filter_scaling(self):
  rng=np.random.default_rng(21);p=pd.DataFrame(rng.normal(size=(25,20)),index=[f'p{i}' for i in range(25)])
  p['mostly_missing']=np.nan;p.loc[p.index[:2],'mostly_missing']=1;p['constant']=3
  p.iloc[0,0]=np.nan
  c=pd.DataFrame({'age':np.arange(25)+30.,'sex':['m']*25,'eln':['Favorable']*25},index=p.index);c.iloc[0,0]=np.nan
  pre=Preprocessor().fit(p,c)
  self.assertNotIn('mostly_missing',pre.genes);self.assertNotIn('constant',pre.genes)
  self.assertAlmostEqual(pre.medians[0],p[0].median());self.assertAlmostEqual(pre.age_median,c.age.median())
  old=pre.ps.mean_.copy();q=p.iloc[:2].copy();q.loc[:,:]=1e6;pre.transform(q,c.iloc[:2])
  np.testing.assert_array_equal(old,pre.ps.mean_)
  self.assertTrue(np.isfinite(pre.transform(p,c)['protein']).all())
 def test_administrative_censoring(self):
  y=Surv.from_arrays([True,True,False],[12,60,70]);z=capped(y)
  np.testing.assert_array_equal(z['event'],[True,False,False]);np.testing.assert_array_equal(z['time'],[12,48,48])
  self.assertEqual(y['time'][1],60)
 def test_bootstrap_pairs_with_ties_and_duplicate_draws(self):
  from report import pair_matrices,pair_counts
  rng=np.random.default_rng(77);n=25
  d=pd.DataFrame({'fold':1,'time':rng.integers(1,6,n),'event':rng.integers(0,2,n).astype(bool),'risk':rng.integers(0,5,n).astype(float)})
  a,b=pair_matrices(d)
  for _ in range(100):
   ix=rng.integers(0,n,n);w=np.bincount(ix,minlength=n);x,y,_=pair_counts(d.iloc[ix])
   self.assertAlmostEqual(w@a@w,x);self.assertAlmostEqual(w@b@w,y)

if __name__=='__main__':unittest.main()
