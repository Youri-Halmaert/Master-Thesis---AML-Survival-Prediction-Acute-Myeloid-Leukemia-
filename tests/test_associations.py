"""Checks of cohort construction, FDR accounting and gene-level interpretation."""

from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.aml_associations import add_fdr, clinical_design, enrichment, protein_frame, representative_genes


class AssociationTests(unittest.TestCase):
    def test_clinical_design_uses_only_baseline_covariates(self):
        frame = pd.DataFrame({"OS [months]": [12, 30, 40], "Death Event": [1, 0, 1],
                              "Age at Diagnosis [Years]": [50, 60, 70],
                              "ELN2017": ["Favorable", "Intermediate", "Adverse"],
                              "Allogeneic HSCT": ["Transplant", "Transplant", "non Transplant"]})
        result = clinical_design(frame)
        self.assertEqual(result.columns.tolist(), ["time", "event", "age_10y", "ELN_Intermediate", "ELN_Adverse"])
        self.assertEqual(result["age_10y"].tolist(), [5, 6, 7])
        self.assertEqual(result.iloc[0][["ELN_Intermediate", "ELN_Adverse"]].tolist(), [0, 0])

    def test_complete_cases_keep_censoring_and_standardize_observed_values(self):
        design = pd.DataFrame({"time": [4, 9, 12, 20], "event": [1, 0, 1, 0],
                               "age_10y": [4, 5, 6, 7], "ELN_Intermediate": [0, 1, 0, 1],
                               "ELN_Adverse": [0, 0, 1, 0]}, index=["a", "b", "c", "d"])
        values = pd.Series([2, np.nan, 4, 6], index=design.index)
        result, sd = protein_frame(design, values)
        self.assertEqual(result.index.tolist(), ["a", "c", "d"])
        self.assertEqual(result["event"].tolist(), [1, 1, 0])
        self.assertEqual(sd, 2)
        self.assertAlmostEqual(result["protein_z"].mean(), 0)
        self.assertAlmostEqual(result["protein_z"].std(ddof=1), 1)

    def test_failed_fit_stays_in_fdr_family_as_nonpositive(self):
        frame = pd.DataFrame({"adjusted_status": ["ok", "ok", "ok", "failed"],
                              "adjusted_p": [0.001, 0.01, 0.04, np.nan]})
        result = add_fdr(frame, "adjusted")
        np.testing.assert_allclose(result["adjusted_q"], [0.004, 0.02, 0.04 * 4 / 3, 1])
        self.assertEqual(result["adjusted_significant"].tolist(), [True, True, False, False])

    def test_gene_representative_is_not_selected_by_p_value(self):
        frame = pd.DataFrame({"protein_group": ["P1", "P2", "P3", "P4"],
                              "PG.Genes": ["G1", "G1", "G2;G3", "G4"],
                              "missing_fraction": [0.01, 0.1, 0, 0],
                              "adjusted_p": [0.5, 0.000001, 0.000001, 0.1]})
        result = representative_genes(frame)
        self.assertEqual(set(result["gene"]), {"G1", "G4"})
        self.assertEqual(result.loc[result.gene.eq("G1"), "protein_group"].iloc[0], "P1")

    def test_pathway_background_is_measured_gene_universe(self):
        names = [f"G{i}" for i in range(20)]
        frame = pd.DataFrame({"gene": names, "adjusted_significant": [True] * 5 + [False] * 15,
                              "adjusted_coef": [0.5] * 20})
        reference = [("Example", "P1", "Example pathway", set(names[:10]) | {"NOT_MEASURED"})]
        result = enrichment(frame, reference)
        row = result.loc[result.direction.eq("all")].iloc[0]
        self.assertEqual(row["universe_n"], 20)
        self.assertEqual(row["measured_genes_n"], 10)
        self.assertEqual(row["overlap_n"], 5)
        self.assertAlmostEqual(row["p"], 252 / 15504)


if __name__ == "__main__":
    unittest.main()
