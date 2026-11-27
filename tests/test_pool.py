import unittest
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from src.aml_pool import PoolPreprocessor, design, linear_shap, grouped_forest_shap, CLINICAL


class PoolTests(unittest.TestCase):
    def test_scaling_is_cohort_specific_and_training_only(self):
        c = pd.DataFrame({'Age at Diagnosis [Years]': [30, 40, 50, 60],
                          'Sex': ['f', 'm', 'f', 'm'], 'ELN2017': ['Favorable'] * 4,
                          'cohort': ['discovery'] * 2 + ['validation'] * 2})
        p = pd.DataFrame({'gene': [1., 3., 100., 104.], 'constant_one_cohort': [1., 1., 4., 5.]})
        pre = PoolPreprocessor().fit(p, c)
        self.assertEqual(pre.genes, ['gene'])
        np.testing.assert_allclose(pre.transform(p, c)[1].ravel(), [-1, 1, -1, 1])
        before = pre.scalers['validation'].mean_.copy()
        changed = p.copy(); changed['gene'] = 10000.
        pre.transform(changed, c)
        np.testing.assert_array_equal(before, pre.scalers['validation'].mean_)
        with self.assertRaises(ValueError):
            pre.transform(p.iloc[::-1], c)

    def test_pca_shap_reconstructs_log_odds_in_protein_space(self):
        rng = np.random.default_rng(5)
        a, b = rng.normal(size=(40, 20)), rng.normal(size=(8, 20))
        ca, cb = rng.normal(size=(40, len(CLINICAL))), rng.normal(size=(8, len(CLINICAL)))
        pca = PCA(n_components=5).fit(a)
        x, z = design(ca, a, 'pca_combined', pca), design(cb, b, 'pca_combined', pca)
        model = LogisticRegression().fit(x, (a[:, 0] > 0).astype(int))
        values, base, original = linear_shap(model, x, z, ca, a, cb, b, 'pca_combined', pca)
        self.assertEqual(values.shape, (8, 25))
        np.testing.assert_allclose(base + values.sum(axis=1), model.decision_function(z))

    def test_grouped_forest_shap_reconstructs_probabilities(self):
        rng = np.random.default_rng(9)
        x, z = rng.normal(size=(40, 20)), rng.normal(size=(3, 20))
        model = RandomForestClassifier(n_estimators=10, random_state=1).fit(x, x[:, 0] > 0)
        values, errors, base, labels, _ = grouped_forest_shap(model, x, z, list(map(str, range(20))), 0, 'remission', 8, paths=8)
        self.assertEqual(labels[-1], 'OTHER_PROTEINS_GROUP')
        self.assertTrue(np.isfinite(errors).all())
        np.testing.assert_allclose(base + values.sum(axis=1), model.predict_proba(z)[:, 1], atol=1e-10)

    def test_grouped_shap_gives_zero_to_unused_features(self):
        x = np.zeros((40, 20)); x[:, 0] = np.arange(40)
        z = x[[2, 35]]
        model = RandomForestClassifier(n_estimators=1, max_depth=1, max_features=None,
                                       bootstrap=False, random_state=1).fit(x, x[:, 0] >= 20)
        values, _, base, labels, _ = grouped_forest_shap(
            model, x, z, list(map(str, range(20))), 0, 'remission', 8, paths=8)
        active = labels.index('0')
        np.testing.assert_allclose(values[:, active], model.predict_proba(z)[:, 1] - base)
        np.testing.assert_allclose(np.delete(values, active, axis=1), 0)


if __name__ == '__main__':
    unittest.main()
