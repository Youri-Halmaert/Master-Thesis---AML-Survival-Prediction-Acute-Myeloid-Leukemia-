"""Check two reported Cox coefficients using a separate Efron likelihood."""

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.aml_data import load_clinical, load_proteome
from src.aml_associations import EXCLUDED_PATIENTS, clinical_design, protein_frame


def main():
    source = ROOT / "Data S1 Discovery Cohort.xlsx"
    all_patients = load_clinical(source)
    patients = all_patients.drop(index=list(EXCLUDED_PATIENTS))
    raw = load_proteome(source, "Unimputed Proteome", all_patients.index)
    output = ROOT / "outputs" / "02_associations_pronostiques"
    primary = pd.read_csv(output / "cox_toutes_proteines.csv").set_index("protein_group")
    records = []
    for accession in ["Q9BVG9", "P53634"]:
        frame, _ = protein_frame(clinical_design(patients), raw.values.loc[patients.index, accession])
        features = frame[["age_10y", "ELN_Intermediate", "ELN_Adverse", "protein_z"]].to_numpy()
        times = frame["time"].to_numpy()
        events = frame["event"].to_numpy().astype(bool)
        risk_sets = [(times >= time, (times == time) & events) for time in np.unique(times[events])]

        def objective(beta):
            eta = features @ beta
            eta -= eta.max()
            exp_eta = np.exp(eta)
            likelihood, score = 0.0, np.zeros(features.shape[1])
            for at_risk, died in risk_sets:
                count = int(died.sum())
                fractions = np.arange(count) / count
                risk = exp_eta[at_risk].sum()
                deaths = exp_eta[died].sum()
                denominators = risk - fractions * deaths
                risk_features = (exp_eta[at_risk, None] * features[at_risk]).sum(axis=0)
                death_features = (exp_eta[died, None] * features[died]).sum(axis=0)
                likelihood += eta[died].sum() - np.log(denominators).sum()
                score += features[died].sum(axis=0) - (
                    (risk_features - fractions[:, None] * death_features) / denominators[:, None]
                ).sum(axis=0)
            return -likelihood, -score

        fitted = minimize(objective, np.zeros(features.shape[1]), jac=True, method="BFGS",
                          options={"gtol": 1e-5, "maxiter": 400})
        difference = abs(float(fitted.x[-1]) - float(primary.loc[accession, "adjusted_coef"]))
        gradient = float(np.abs(fitted.jac).max())
        if not fitted.success or difference > 2e-4 or gradient > 1e-5:
            raise RuntimeError(f"Independent check failed for {accession}: {fitted.message}; delta={difference}")
        records.append({"protein_group": accession, "n": len(frame), "events": int(events.sum()),
                        "independent_efron_coef": float(fitted.x[-1]),
                        "lifelines_coef": float(primary.loc[accession, "adjusted_coef"]),
                        "absolute_difference": difference, "optimizer_success": bool(fitted.success),
                        "gradient_max_abs": gradient})
        print(f"{accession}: independent coefficient delta={difference:.3g}; optimizer converged.")
    (output / "verification_cox_independante.json").write_text(json.dumps(records, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
