import unittest
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from src.aml_targets import parameters, select, PANELS, individual_forest_shap


class TargetTests(unittest.TestCase):
    def test_pca_grid_respects_panel_size(self):
        for panel, genes in PANELS.items():
            for task in ['survival', 'remission']:
                self.assertTrue(all(1 <= p['components'] <= len(genes) for p in parameters(task, 'pca', panel)))

    def test_incomplete_candidate_cannot_win(self):
        rows = [{'task': 'survival', 'family': 'linear', 'param_id': 0, 'score': .6}] * 3
        rows += [{'task': 'survival', 'family': 'linear', 'param_id': 1, 'score': .9}] * 2
        self.assertEqual(select(rows, 'survival', 'linear')[0], 0)

    def test_small_panel_shap_has_no_residual_and_zero_for_unused_inputs(self):
        x = np.zeros((40, 7)); x[:, 0] = np.arange(40)
        test = x[[2, 35]]
        model = RandomForestClassifier(n_estimators=1, max_depth=1, max_features=None,
                                       bootstrap=False, random_state=1).fit(x, x[:, 0] >= 20)
        values, se, base = individual_forest_shap(model, x, test, 'remission', 1, paths=8)
        self.assertEqual(values.shape, test.shape)
        np.testing.assert_allclose(values[:, 1:], 0)
        np.testing.assert_allclose(values[:, 0] + base, model.predict_proba(test)[:, 1])
        self.assertTrue(np.isfinite(se).all())


if __name__ == '__main__':
    unittest.main()
