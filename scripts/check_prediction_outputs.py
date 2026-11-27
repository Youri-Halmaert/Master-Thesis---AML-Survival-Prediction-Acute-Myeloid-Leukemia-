"""Check cohort identities, nested partitions and exported prediction results."""

import json
from pathlib import Path
import sys

import nbformat
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.aml_data import load_clinical
from src.aml_associations import EXCLUDED_PATIENTS, sha256
from src.aml_prediction import CONFIG


def main():
    out = ROOT / "outputs" / "03_stabilite_prediction"
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["complete"] and not manifest["validation_cohort_used"]
    assert manifest["cache_key"]["source_sha256"] == sha256(ROOT / "Data S1 Discovery Cohort.xlsx")
    assert manifest["cache_key"]["code_sha256"] == sha256(ROOT / "src" / "aml_prediction.py")
    assert manifest["cache_key"]["config"] == CONFIG
    clinical = load_clinical(ROOT / "Data S1 Discovery Cohort.xlsx").drop(index=list(EXCLUDED_PATIENTS))
    ids = set(clinical.index)
    assert len(ids) == 174 and clinical["Death Event"].sum() == 66

    audit = json.loads((out / "audit_partitions.json").read_text(encoding="utf-8"))
    assert len(audit) == 15
    checkpoints = list((out / "checkpoints").glob("repeat_*_fold_*.json"))
    assert len(checkpoints) == 15
    assert all(json.loads(path.read_text(encoding="utf-8"))["key"] == manifest["cache_key"] for path in checkpoints)
    tested = {repeat: [] for repeat in range(1, 4)}
    for split in audit:
        train, test = set(split["outer_train_ids"]), set(split["outer_test_ids"])
        assert not train & test and train | test == ids
        assert len(train) + len(test) == 174
        tested[split["repeat"]].extend(split["outer_test_ids"])
        inner_tested = []
        assert len(split["inner_splits"]) == 3
        for inner in split["inner_splits"]:
            a, b = set(inner["train_ids"]), set(inner["validation_ids"])
            assert not a & b and a | b == train
            assert not (a | b) & test
            inner_tested.extend(inner["validation_ids"])
        assert set(inner_tested) == train and len(inner_tested) == len(train)
    assert all(set(values) == ids and len(values) == 174 for values in tested.values())

    predictions = pd.read_csv(out / "predictions_hors_apprentissage.csv")
    assert len(predictions) == 2088 and set(predictions["ID"]) == ids
    assert not predictions.duplicated(["repeat", "model", "ID"]).any()
    assert predictions.groupby(["model", "ID"]).size().eq(3).all()
    values = predictions[["risk_within_fold", "survival_12", "survival_24"]].to_numpy()
    assert np.isfinite(values).all()
    assert ((values[:, 1:] >= 0) & (values[:, 1:] <= 1)).all()
    assert (values[:, 1] >= values[:, 2] - 1e-9).all()
    np.testing.assert_allclose(predictions["time"], clinical.loc[predictions["ID"], "OS [months]"])
    np.testing.assert_array_equal(predictions["event"].astype(int), clinical.loc[predictions["ID"], "Death Event"].astype(int))
    for split in audit:
        part = predictions.loc[predictions["repeat"].eq(split["repeat"]) & predictions["fold"].eq(split["fold"])]
        assert set(part["ID"]) == set(split["outer_test_ids"])
        assert part.groupby("model").size().eq(len(split["outer_test_ids"])).all()

    metrics = pd.read_csv(out / "metriques_partitions.csv")
    measures = ["uno_cindex_36", "brier_12", "brier_24", "ibs_12_24"]
    assert len(metrics) == 60 and not metrics.duplicated(["repeat", "fold", "model"]).any()
    assert np.isfinite(metrics[measures]).all().all()
    assert metrics[measures].ge(0).all().all() and metrics[measures].le(1).all().all()
    assert metrics["n_train"].add(metrics["n_test"]).eq(174).all()
    assert metrics["events_train"].add(metrics["events_test"]).eq(66).all()
    comparison = pd.read_csv(out / "comparaison_modeles.csv").set_index("model")
    calculated = metrics.groupby("model")[measures].mean()
    np.testing.assert_allclose(comparison.loc[calculated.index, ["cindex_mean", "brier12_mean", "brier24_mean", "ibs_mean"]], calculated)

    grid = pd.read_csv(out / "choix_hyperparametres.csv")
    chosen = grid.loc[grid["chosen"]]
    assert len(chosen) == 30
    assert chosen.groupby(["repeat", "fold", "model"]).size().eq(1).all()
    assert chosen["valid_inner_folds"].eq(3).all()
    assert chosen["l1_ratio"].isin(CONFIG["l1_ratios"]).all()
    assert chosen["alpha_fraction"].isin(CONFIG["alpha_fractions"]).all()
    selected = pd.read_csv(out / "proteines_selectionnees_partitions.csv")
    eligible = pd.read_csv(out / "proteines_eligibles_partitions.csv")
    assert not selected.duplicated(["repeat", "fold", "model", "protein_group"]).any()
    allowed = set(map(tuple, eligible[["repeat", "fold", "protein_group"]].to_numpy()))
    assert all(tuple(row) in allowed for row in selected[["repeat", "fold", "protein_group"]].to_numpy())
    selected_counts = selected.groupby(["repeat", "fold", "model"]).size()
    for row in metrics.loc[metrics["model"].isin(["proteomic", "combined"])].itertuples():
        assert selected_counts.get((row.repeat, row.fold, row.model), 0) == row.selected_proteins

    boot = pd.read_csv(out / "bootstrap_candidats_detail.csv")
    assert len(boot) == 1050 and boot["bootstrap"].nunique() == 150
    assert boot.groupby("protein_group").size().eq(150).all()
    notebook = nbformat.read(ROOT / "03_stabilite_prediction.ipynb", as_version=4)
    nbformat.validate(notebook)
    cells = [cell for cell in notebook.cells if cell.cell_type == "code"]
    assert all(cell.execution_count is not None for cell in cells)
    outputs = [output for cell in cells for output in cell.outputs]
    assert not any(output.output_type == "error" for output in outputs)
    embedded = sum("image/png" in output.get("data", {}) for output in outputs)
    assert embedded == 5
    result = {"passed": True, "patients": len(ids), "outer_partitions": len(audit),
              "predictions": len(predictions), "bootstrap_fits": len(boot), "embedded_figures": embedded,
              "source_sha256": manifest["cache_key"]["source_sha256"],
              "engine_sha256": manifest["cache_key"]["code_sha256"]}
    (out / "verification.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
