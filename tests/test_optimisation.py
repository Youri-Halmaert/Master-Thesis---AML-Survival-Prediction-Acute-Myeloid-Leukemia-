import unittest
import numpy as np
import pandas as pd
from src.aml_optimisation import choose_threshold, select_candidate, grids, Representation, PATHWAYS
from src.aml_targets import PANELS


class OptimisationTests(unittest.TestCase):
    def test_threshold_can_recover_non_remissions_without_changing_probabilities(self):
        y = np.array([0, 0, 1, 1]); p = np.array([.6, .65, .8, .9]); original = p.copy()
        threshold, score = choose_threshold(y, p)
        self.assertGreater(threshold, .65); self.assertLessEqual(threshold, .8)
        self.assertEqual(score, 1); np.testing.assert_array_equal(p, original)

    def test_threshold_ties_prefer_half(self):
        self.assertEqual(choose_threshold(np.array([0,1]), np.array([.1,.9]))[0], .5)

    def test_incomplete_configuration_is_rejected(self):
        rows = [{'candidate': 0, 'score': .6}] * 3 + [{'candidate': 1, 'score': .9}] * 2
        self.assertEqual(select_candidate(rows)[0], 0)

    def test_class_weights_tested_and_clinical_controls_share_grids(self):
        self.assertEqual(grids('survival', 'clinical_linear'), grids('survival', 'mito_linear'))
        self.assertEqual(grids('remission', 'clinical_forest'), grids('remission', 'therapeutic_forest'))
        self.assertEqual({p['weight'] for p in grids('remission', 'clinical_forest')}, {None, 'balanced'})

    def test_pathway_scores_are_means_without_outcome_weights(self):
        rep = Representation(); rep.pathway_indices = [[0,1],[1,2]]
        np.testing.assert_allclose(rep.pathway_scores(np.array([[1.,3.,5.]])), [[2.,4.]])

    def test_new_representations_do_not_refit_on_evaluation_patients(self):
        rng = np.random.default_rng(41)
        genes = sum(PANELS.values(), []) + [f'g{i}' for i in range(25)]
        p = pd.DataFrame(rng.normal(size=(40,len(genes))),columns=genes)
        c = pd.DataFrame({'Age at Diagnosis [Years]':np.arange(40)+30,
                          'Sex':['f','m']*20,'ELN2017':['Favorable','Adverse']*20,
                          'cohort':['discovery']*20+['validation']*20})
        pathways = {k:genes[i:i+4] for i,k in enumerate(PATHWAYS)}
        rep = Representation().fit(p,c,pathways)
        before = [rep.pca.components_.copy(),rep.pca_scaler.mean_.copy(),rep.path_scaler.mean_.copy()]
        transformed = rep.transform(p*1000,c)
        self.assertEqual(transformed['pca_25'].shape,(40,30))
        for a,b in zip(before,[rep.pca.components_,rep.pca_scaler.mean_,rep.path_scaler.mean_]):
            np.testing.assert_array_equal(a,b)


if __name__ == '__main__': unittest.main()
