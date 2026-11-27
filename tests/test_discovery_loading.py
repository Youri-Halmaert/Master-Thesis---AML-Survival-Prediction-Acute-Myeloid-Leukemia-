"""Regression checks for the Excel parsing errors found in the original analysis."""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.aml_data import ANNOTATION_COLUMNS, load_proteome, numeric_strict


class DiscoveryLoadingTests(unittest.TestCase):
    def setUp(self):
        self.patients = pd.Index(["F65", "F103"], name="ID")
        self.fixture = pd.DataFrame([
            ["[2] 20190919_QX0_sample1.raw", "[3] 20190919_QX0_sample2.raw", "", "", "", ""],
            ["16.00975", "18.45243", "P04217", "A1BG", "P04217", "A1BG_HUMAN"],
            ["NaN", "12.0", "P00002;P00003", "G2;G3", "P00002;P00003", "GROUP2"],
        ], columns=["F103", "F65", *ANNOTATION_COLUMNS])

    def load(self, fixture=None):
        with patch("src.aml_data.pd.read_excel", return_value=self.fixture if fixture is None else fixture):
            return load_proteome(Path("unused.xlsx"), "Unimputed Proteome", self.patients)

    def test_first_patient_kept_and_annotation_columns_separated(self):
        result = self.load()
        self.assertEqual(result.values.index.tolist(), ["F65", "F103"])
        self.assertEqual(result.values.shape, (2, 2))
        self.assertAlmostEqual(result.values.loc["F103", "P04217"], 16.00975)
        self.assertAlmostEqual(result.values.loc["F65", "P04217"], 18.45243)
        self.assertTrue(np.isnan(result.values.loc["F103", "P00002;P00003"]))
        self.assertEqual(result.annotations.loc["P00002;P00003", "PG.Genes"], "G2;G3")
        self.assertEqual(result.acquisitions.index.tolist(), ["F65", "F103"])

    def test_unknown_patient_rejected(self):
        fixture = self.fixture.rename(columns={"F103": "F999"})
        with self.assertRaisesRegex(ValueError, "patient mismatch"):
            self.load(fixture)

    def test_duplicate_protein_groups_rejected(self):
        fixture = self.fixture.copy()
        fixture.loc[2, "PG.ProteinAccessions"] = "P04217"
        with self.assertRaisesRegex(ValueError, "duplicated protein"):
            self.load(fixture)

    def test_protein_row_not_silently_discarded_as_acquisition(self):
        fixture = self.fixture.iloc[1:].copy()
        with self.assertRaisesRegex(ValueError, "acquisition row"):
            self.load(fixture)

    def test_unexpected_numeric_text_rejected(self):
        fixture = self.fixture.copy()
        fixture.loc[1, "F103"] = "measurement-error"
        with self.assertRaisesRegex(ValueError, "unexpected nonnumeric"):
            self.load(fixture)

    def test_documented_missing_tokens_and_zero(self):
        values = numeric_strict(pd.DataFrame({"a": ["", "NaN", None, "0", "2.5"]}), "test")
        self.assertTrue(values.iloc[:3, 0].isna().all())
        self.assertEqual(values.iloc[3, 0], 0.0)
        self.assertEqual(values.iloc[4, 0], 2.5)

    def test_infinite_measurements_rejected(self):
        with self.assertRaisesRegex(ValueError, "infinite"):
            numeric_strict(pd.DataFrame({"a": [np.inf]}), "test")


if __name__ == "__main__":
    unittest.main()
