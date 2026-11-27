import sys
from pathlib import Path
import unittest
import warnings
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import run_china_validation as run
from sklearn.exceptions import ConvergenceWarning

class ChinaValidationTests(unittest.TestCase):
    def test_nonconverged_fit_cannot_enter_model_comparison(self):
        class Nonconverged:
            def fit(self,x,y):
                warnings.warn('Iteration budget exhausted',ConvergenceWarning)
                return self
        notes=[]
        with self.assertRaises(RuntimeError):
            run.core.checked_fit(Nonconverged(),None,None,'test',notes)
        self.assertEqual(notes[0]['category'],'ConvergenceWarning')

    def test_endpoint_conversion_does_not_invent_remission(self):
        raw=pd.DataFrame({'Age':[40,60],'Sex':['F','M'],'ELN_risk_2017':['Favorable','Adverse'],
                          'OS':[365.25,730.5],'OS_status':[0,1],'EFS':[100,200],'EFS_status':[1,1]},index=['a','b'])
        os=run.clinical(raw,'OS');efs=run.clinical(raw,'EFS')
        np.testing.assert_allclose(os['OS [months]'],[12,24])
        np.testing.assert_array_equal(os['Death Event'],[0,1])
        np.testing.assert_allclose(efs['OS [months]'],np.array([100,200])/30.4375)
        self.assertNotIn('CR1',os)
        self.assertEqual(os.Sex.tolist(),['f','m'])
    def test_training_scaling_is_insensitive_to_test_outliers(self):
        c=pd.DataFrame({'Age at Diagnosis [Years]':[40,50,60,70],'Sex':['f','m','f','m'],
                        'ELN2017':['Favorable','Intermediate','Adverse','Favorable']},index=list('abcd'))
        p=pd.DataFrame({'p':[1.,2.,4.,8.],'constant':[3.]*4},index=c.index)
        pre=run.core.Preprocessor().fit(p,c)
        mean=pre.ps.mean_.copy();ext=p*1e6
        _,z=pre.transform(ext,c)
        np.testing.assert_array_equal(pre.ps.mean_,mean)
        np.testing.assert_allclose(z[:,0],(ext.p-mean[0])/pre.ps.scale_[0])
        self.assertEqual(pre.genes,['p'])

if __name__=='__main__':unittest.main()
