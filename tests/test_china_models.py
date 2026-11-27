import unittest
from pathlib import Path
import numpy as np
from src import aml_china_models as m

ROOT=Path(__file__).resolve().parents[1]

class ChinaModelsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw,cls.p,cls.ann,cls.panels,cls.pathways=m.load_data(ROOT)

    def test_endpoints_are_not_remission(self):
        self.assertNotIn('CR1',self.raw)
        for ep in ['OS','EFS']:
            c=m.clinical(self.raw,ep)
            np.testing.assert_allclose(c['OS [months]'],self.raw[ep]/30.4375)
            np.testing.assert_array_equal(c['Death Event'],self.raw[ep+'_status'])

    def test_panels_and_models(self):
        self.assertEqual(self.panels['therapeutic_targets_2'],['P10415','Q08722'])
        self.assertIn('Q9NUQ9',self.panels['mito_panel_5'])
        self.assertEqual(sum(len(m.variants(pr)) for pr in ['06','07','08'])+1,26)
        self.assertTrue(all(len(x)>=3 for x in self.pathways.values()))

    def test_preprocessing_training_only(self):
        c=m.clinical(self.raw,'OS'); p=self.p.iloc[:40]
        pre=m.Designs().fit(p,c.iloc[:40],self.panels,self.pathways,True)
        self.assertEqual(pre.pre.training_ids,list(c.index[:40]))
        train=pre.transform(p,c.iloc[:40]);test=pre.transform(self.p.iloc[40:42],c.iloc[40:42])
        np.testing.assert_allclose(train['c'].mean(axis=0),0,atol=1e-12)
        self.assertEqual(train['c'].shape[1],4)
        for pr in ['06','07','08']:
            for name in m.variants(pr):
                if name=='null': continue
                x=pre.design(test,pr,name,m.grid(pr,name)[0])
                self.assertEqual(len(x),2)
                self.assertTrue(np.isfinite(x).all())

    def test_candidate_requires_all_inner_folds(self):
        rows=[{'candidate':0,'score':.99},{'candidate':0,'score':.99}]
        rows += [{'candidate':1,'score':.6} for _ in range(3)]
        self.assertEqual(m.opt.select_candidate(rows)[0],1)

if __name__=='__main__': unittest.main()
