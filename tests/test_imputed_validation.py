import unittest
import numpy as np
import pandas as pd
from src.aml_imputed_validation import Preprocessor, canonical_accessions, gene_rows, select_remission, normalize_clinical

class ImputedValidationTests(unittest.TestCase):
    def setUp(self):
        self.c=pd.DataFrame({'Age at Diagnosis [Years]':[30,40,50,60], 'Sex':['f','m','f','m'],
            'ELN2017':['Favorable','Intermediate','Intermediate','Adverse']},index=list('abcd'))
        self.p=pd.DataFrame({'g':[1.,2.,3.,4.],'constant':[2.,2.,2.,2.]},index=self.c.index)
    def test_no_leakage_and_sex_included(self):
        pre=Preprocessor().fit(self.p,self.c)
        self.assertEqual(pre.genes,['g']);self.assertEqual(pre.clinical_array(self.c).shape,(4,4))
        np.testing.assert_array_equal(pre.clinical_array(self.c)[:,1],[0,1,0,1])
        altered=self.p.copy();altered['g']=1e6
        before=pre.ps.mean_.copy();pre.transform(altered,self.c)
        np.testing.assert_array_equal(before,pre.ps.mean_)
    def test_target_adaptation_is_separate_and_handles_constants(self):
        pre=Preprocessor().fit(self.p,self.c);before=pre.ps.mean_.copy()
        z,scaler=pre.target_proteins(self.p.assign(g=99.))
        np.testing.assert_array_equal(z,0);np.testing.assert_array_equal(pre.ps.mean_,before)
        self.assertEqual(scaler.var_[0],0)
    def test_missing_eln_uses_training_mode(self):
        pre=Preprocessor().fit(self.p,self.c);test=self.c.iloc[:1].copy();test['ELN2017']=np.nan
        self.assertEqual(pre.clinical_array(test)[0,2],1)
    def test_mapping_rejects_duplicate_and_ambiguous_genes(self):
        d=pd.DataFrame({'g':['ABC','ABC','X;Y','Z',None]})
        self.assertEqual(gene_rows(d,'g'),{'Z':3})
        self.assertEqual(canonical_accessions('P12345-2;Q12345'),{'P12345','Q12345'})
    def test_selection_ignores_incomplete_candidate(self):
        rows=[{'C':.01,'score':.2}]*3+[{'C':.1,'score':.198}]*3+[{'C':1.,'score':0.}]*2
        self.assertEqual(select_remission(rows),.01)

if __name__=='__main__':unittest.main()
