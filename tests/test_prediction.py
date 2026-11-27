"""Leakage, censoring and nested-selection regression checks."""

from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd
from sksurv.util import Surv

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.aml_prediction import TrainingPreprocessor, administrative_censor, choose_parameters, prediction_metrics


class PredictionTests(unittest.TestCase):
    def setUp(self):
        self.clinical = pd.DataFrame({"Age at Diagnosis [Years]": [40, 50, 60, 70, 80],
                                     "ELN2017": ["Favorable", "Intermediate", "Adverse", "Favorable", "Adverse"],
                                     "OS [months]": [10, 20, 30, 40, 50], "Death Event": [1, 0, 1, 0, 1]},
                                    index=["a", "b", "c", "d", "e"])
        self.proteins = pd.DataFrame({"P1": [1, 2, 3, 4, np.nan], "constant": [5] * 5,
                                     "missing": [np.nan] * 5, "too_sparse": [1, np.nan, np.nan, np.nan, np.nan]},
                                    index=self.clinical.index)

    def test_preprocessing_never_learns_from_evaluation_extremes(self):
        prepared = TrainingPreprocessor().fit(self.proteins, self.clinical)
        self.assertEqual(prepared.groups_, ["P1"])
        self.assertEqual(prepared.imputer_.statistics_.tolist(), [2.5])
        original_mean = prepared.protein_scaler_.mean_.copy()
        evaluation_proteins = self.proteins.iloc[:1].rename(index={"a": "test"}).copy()
        evaluation_clinical = self.clinical.iloc[:1].rename(index={"a": "test"}).copy()
        evaluation_proteins.loc["test", "P1"] = 1000000
        prepared.transform(evaluation_proteins, evaluation_clinical)
        np.testing.assert_array_equal(original_mean, prepared.protein_scaler_.mean_)
        self.assertNotIn("test", prepared.training_ids_)

    def test_mismatched_patient_order_rejected(self):
        with self.assertRaisesRegex(ValueError, "identifiers differ"):
            TrainingPreprocessor().fit(self.proteins, self.clinical.iloc[::-1])

    def test_administrative_censoring_does_not_create_deaths(self):
        y = Surv.from_arrays([True, True, False], [12, 60, 70])
        original = y.copy()
        result = administrative_censor(y, 48)
        self.assertEqual(result["event"].tolist(), [True, False, False])
        self.assertEqual(result["time"].tolist(), [12, 48, 48])
        np.testing.assert_array_equal(y, original)

    def test_hyperparameter_choice_requires_all_inner_folds(self):
        grid = pd.DataFrame({"mean_uno_cindex": [0.72, 0.715, 0.99], "valid_inner_folds": [3, 3, 2],
                             "mean_selected_proteins": [20, 2, 0], "alpha_fraction": [0.1, 0.5, 1],
                             "l1_ratio": [0.5, 0.9, 0.5]})
        chosen = choose_parameters(grid)
        self.assertEqual(chosen["mean_selected_proteins"], 2)
        self.assertEqual(chosen["alpha_fraction"], 0.5)

    def test_brier_agrees_with_squared_error_when_no_early_censoring(self):
        train = Surv.from_arrays([True] * 8, [5, 10, 20, 30, 40, 50, 60, 70])
        test = Surv.from_arrays([True] * 5, [8, 18, 25, 45, 55])
        probability = np.full((5, 13), 0.8)
        metrics, _ = prediction_metrics(train, test, -test["time"], probability)
        self.assertAlmostEqual(metrics["uno_cindex_36"], 1)
        self.assertAlmostEqual(metrics["brier_12"], np.mean((np.array([0, 1, 1, 1, 1]) - 0.8) ** 2))
        self.assertAlmostEqual(metrics["brier_24"], np.mean((np.array([0, 0, 1, 1, 1]) - 0.8) ** 2))


if __name__ == "__main__":
    unittest.main()
