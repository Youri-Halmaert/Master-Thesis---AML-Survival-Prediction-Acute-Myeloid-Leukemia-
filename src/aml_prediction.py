"""Nested internal validation and conditional bootstrap stability for AML survival."""

import importlib.metadata
import json
from pathlib import Path
import warnings

from joblib import Parallel, delayed, parallel_config
from lifelines import KaplanMeierFitter
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.impute import SimpleImputer
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxnetSurvivalAnalysis, CoxPHSurvivalAnalysis
from sksurv.metrics import brier_score, concordance_index_ipcw, integrated_brier_score
from sksurv.util import Surv

from src.aml_data import load_clinical, load_proteome
from src.aml_associations import EXCLUDED_PATIENTS, clinical_design, fit_one_protein, save_csv, sha256


CONFIG = {
    "excluded_patients": list(EXCLUDED_PATIENTS), "outer_folds": 5, "outer_repeats": 3,
    "inner_folds": 3, "seed": 20261014, "stratification": "Death indicator x ELN",
    "maximum_missing_fraction": 0.20, "imputation": "Training protein median",
    "scaling": "Training mean and standard deviation after imputation",
    "l1_ratios": [0.5, 0.9], "alpha_fractions": [1.0, 0.7, 0.5, 0.3, 0.2, 0.1, 0.05],
    "alpha_max": "Estimated separately on each training subset",
    "inner_selection_margin": 0.01,
    "inner_selection": "Fewest proteins within 0.01 of best mean Uno C-index",
    "combined_clinical_penalty_factor": 0.0,
    "coxnet_tolerance": 1e-6, "coxnet_max_iter": 1000000, "ties": "Breslow",
    "numerical_recovery": "Refit penalties individually when the joint path is not converged",
    "outer_numerical_recovery": "Warm penalty path; if necessary try another inner-ranked setting using training data only",
    "concordance_tau_months": 36.0, "metric_administrative_censor_months": 48.0,
    "brier_horizons_months": [12.0, 24.0], "ibs_interval_months": [12.0, 24.0],
    "bootstrap_repetitions": 150, "bootstrap_scope": "Conditional on seven previously identified candidates",
    "models": ["KM", "clinical", "proteomic", "combined"],
    "validation_cohort_used": False,
}
TIMES = np.linspace(12.0, 24.0, 13)
CLINICAL_FEATURES = ["clinical_age", "clinical_ELN_Intermediate", "clinical_ELN_Adverse"]


def clinical_features(clinical):
    frame = clinical_design(clinical).drop(columns=["time", "event"])
    frame.columns = CLINICAL_FEATURES
    return frame


def outcome(clinical):
    return Surv.from_arrays(clinical["Death Event"].astype(bool), clinical["OS [months]"].astype(float))


def administrative_censor(y, cap=CONFIG["metric_administrative_censor_months"]):
    result = y.copy()
    result["event"] &= result["time"] <= cap
    result["time"] = np.minimum(result["time"], cap)
    return result


class TrainingPreprocessor:
    """Fit protein eligibility, imputation and scaling on training patients only."""
    def fit(self, proteins, clinical):
        if not proteins.index.equals(clinical.index):
            raise ValueError("Clinical and proteomic training identifiers differ")
        eligible = proteins.isna().mean().le(CONFIG["maximum_missing_fraction"]) & proteins.var(ddof=1).gt(0)
        self.groups_ = list(proteins.columns[eligible])
        if not self.groups_:
            raise ValueError("No eligible proteins in this training subset")
        self.training_ids_ = list(proteins.index)
        self.imputer_ = SimpleImputer(strategy="median")
        self.protein_scaler_ = StandardScaler()
        self.clinical_scaler_ = StandardScaler()
        filled = self.imputer_.fit_transform(proteins[self.groups_])
        self.protein_scaler_.fit(filled)
        self.clinical_scaler_.fit(clinical_features(clinical))
        return self

    def transform(self, proteins, clinical):
        if not proteins.index.equals(clinical.index):
            raise ValueError("Clinical and proteomic evaluation identifiers differ")
        p = self.protein_scaler_.transform(self.imputer_.transform(proteins[self.groups_]))
        c = self.clinical_scaler_.transform(clinical_features(clinical))
        if not np.isfinite(p).all() or not np.isfinite(c).all():
            raise ValueError("Nonfinite processed predictors")
        return c, p


def model_matrix(c, p, kind):
    if kind == "proteomic":
        return np.asfortranarray(p), np.ones(p.shape[1]), 0
    if kind == "combined":
        return np.asfortranarray(np.column_stack([c, p])), np.r_[np.zeros(c.shape[1]), np.ones(p.shape[1])], c.shape[1]
    raise ValueError(f"Unknown elastic net model: {kind}")


def fit_path(X, y, penalty, l1_ratio, fractions=None, baseline=False):
    fractions = CONFIG["alpha_fractions"] if fractions is None else fractions
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        probe = CoxnetSurvivalAnalysis(n_alphas=2, alpha_min_ratio=0.95, l1_ratio=l1_ratio,
                                      penalty_factor=penalty, tol=CONFIG["coxnet_tolerance"],
                                      max_iter=CONFIG["coxnet_max_iter"]).fit(X, y)
        alpha_max = float(probe.alphas_[0])
        if not np.isfinite(alpha_max) or alpha_max <= 0:
            raise ValueError("Invalid training alpha maximum")
        requested = alpha_max * np.asarray(fractions)
        fitted = CoxnetSurvivalAnalysis(alphas=requested, l1_ratio=l1_ratio, penalty_factor=penalty,
                                        tol=CONFIG["coxnet_tolerance"], max_iter=CONFIG["coxnet_max_iter"],
                                        fit_baseline_model=baseline).fit(X, y)
    notes = [f"{item.category.__name__}: {item.message}" for item in captured]
    if any(issubclass(item.category, (ConvergenceWarning, RuntimeWarning)) for item in captured):
        raise RuntimeError("Numerical warning during Coxnet fitting: " + " | ".join(notes))
    if len(fitted.alphas_) != len(requested) or not np.allclose(fitted.alphas_, requested):
        raise RuntimeError("Coxnet did not return the full requested penalty path")
    if not np.isfinite(fitted.coef_).all():
        raise RuntimeError("Nonfinite Coxnet coefficients")
    return fitted, alpha_max, notes


def uno_score(y_train, y_test, risk):
    return float(concordance_index_ipcw(administrative_censor(y_train), administrative_censor(y_test),
                                        risk, tau=CONFIG["concordance_tau_months"])[0])


def prediction_metrics(y_train, y_test, risk, survival):
    if survival.shape != (len(y_test), len(TIMES)):
        raise ValueError("Wrong survival prediction dimensions")
    if not np.isfinite(survival).all() or (survival < -1e-9).any() or (survival > 1 + 1e-9).any():
        raise ValueError("Invalid survival probabilities")
    if (np.diff(survival, axis=1) > 1e-8).any():
        raise ValueError("Survival curves are increasing")
    a, b = administrative_censor(y_train), administrative_censor(y_test)
    _, scores = brier_score(a, b, survival, TIMES)
    return {"uno_cindex_36": uno_score(y_train, y_test, risk),
            "brier_12": float(scores[0]), "brier_24": float(scores[-1]),
            "ibs_12_24": float(integrated_brier_score(a, b, survival, TIMES))}, scores


def choose_parameters(grid):
    available = grid.loc[grid["valid_inner_folds"].eq(CONFIG["inner_folds"])].copy()
    if not len(available):
        raise RuntimeError("No hyperparameter setting completed all inner folds")
    best = float(available["mean_uno_cindex"].max())
    near_best = available.loc[available["mean_uno_cindex"].ge(best - CONFIG["inner_selection_margin"])]
    selected = near_best.sort_values(["mean_selected_proteins", "alpha_fraction", "l1_ratio"],
                                    ascending=[True, False, False]).iloc[0]
    return selected


def run_outer_fold(repeat, fold, train, test, proteins, clinical, strata, restored_choices=None):
    y = outcome(clinical)
    train_ids, test_ids = list(clinical.index[train]), list(clinical.index[test])
    if set(train_ids) & set(test_ids):
        raise RuntimeError("Overlapping training and evaluation patients")
    context = {"repeat": repeat, "fold": fold}
    inner_splitter = StratifiedKFold(CONFIG["inner_folds"], shuffle=True,
                                     random_state=CONFIG["seed"] + repeat * 100 + fold)
    tuning, notes, split_audit = [], [], []
    for inner_fold, (inner_train, inner_test) in enumerate(inner_splitter.split(train, strata[train]), 1):
        a, b = train[inner_train], train[inner_test]
        pre = TrainingPreprocessor().fit(proteins.iloc[a], clinical.iloc[a])
        ca, pa = pre.transform(proteins.iloc[a], clinical.iloc[a])
        cb, pb = pre.transform(proteins.iloc[b], clinical.iloc[b])
        split_audit.append({**context, "inner_fold": inner_fold,
                            "train_ids": list(clinical.index[a]), "validation_ids": list(clinical.index[b]),
                            "n_retained_proteins": len(pre.groups_)})
        if restored_choices is not None:
            continue
        for kind in ["proteomic", "combined"]:
            Xa, penalty, clinical_count = model_matrix(ca, pa, kind)
            Xb, _, _ = model_matrix(cb, pb, kind)
            for mixing in CONFIG["l1_ratios"]:
                try:
                    estimator, alpha_max, messages = fit_path(Xa, y[a], penalty, mixing)
                    notes.extend([{**context, "phase": "inner", "inner_fold": inner_fold, "model": kind,
                                   "l1_ratio": mixing, "message": message} for message in messages])
                    for j, fraction in enumerate(CONFIG["alpha_fractions"]):
                        risk = estimator.predict(Xb, alpha=float(estimator.alphas_[j]))
                        score = uno_score(y[a], y[b], risk)
                        count = int(np.count_nonzero(np.abs(estimator.coef_[clinical_count:, j]) > 1e-8))
                        tuning.append({"inner_fold": inner_fold, "model": kind, "l1_ratio": mixing,
                                       "alpha_fraction": fraction, "uno": score, "selected_proteins": count})
                except (ArithmeticError, ValueError, RuntimeError) as error:
                    notes.append({**context, "phase": "inner_failure", "inner_fold": inner_fold,
                                  "model": kind, "l1_ratio": mixing, "message": f"{type(error).__name__}: {error}"})
                    # A failure at the end of a shared path must not erase stable strong penalties.
                    # Retry the same grid separately, retaining only fully converged fits.
                    for fraction in CONFIG["alpha_fractions"]:
                        try:
                            single, _, single_notes = fit_path(Xa, y[a], penalty, mixing, fractions=[fraction])
                            risk = single.predict(Xb)
                            score = uno_score(y[a], y[b], risk)
                            count = int(np.count_nonzero(np.abs(single.coef_[clinical_count:, 0]) > 1e-8))
                            tuning.append({"inner_fold": inner_fold, "model": kind, "l1_ratio": mixing,
                                           "alpha_fraction": fraction, "uno": score, "selected_proteins": count})
                            notes.extend([{**context, "phase": "inner_recovered", "inner_fold": inner_fold,
                                           "model": kind, "l1_ratio": mixing, "alpha_fraction": fraction,
                                           "message": message} for message in single_notes])
                        except (ArithmeticError, ValueError, RuntimeError) as single_error:
                            notes.append({**context, "phase": "single_penalty_failure", "inner_fold": inner_fold,
                                          "model": kind, "l1_ratio": mixing, "alpha_fraction": fraction,
                                          "message": f"{type(single_error).__name__}: {single_error}"})
    if restored_choices is None:
        tuning = pd.DataFrame(tuning)
        grid = tuning.groupby(["model", "l1_ratio", "alpha_fraction"]).agg(
            mean_uno_cindex=("uno", "mean"), valid_inner_folds=("uno", "count"),
            mean_selected_proteins=("selected_proteins", "mean"),
        ).reset_index()
        grid["choice_origin"] = "current_inner_cv"
    else:
        grid = pd.DataFrame([{"model": kind, "l1_ratio": row["l1_ratio"],
                              "alpha_fraction": row["alpha_fraction"],
                              "mean_uno_cindex": row["inner_chosen_uno"],
                              "valid_inner_folds": CONFIG["inner_folds"],
                              "mean_selected_proteins": None,
                              "choice_origin": "preserved_completed_inner_cv"}
                             for kind, row in restored_choices.items()])
        notes.append({**context, "phase": "preserved_inner_choice", "model": "both",
                      "message": "Completed nested inner settings reused; outer predictions recomputed using a warm penalty path."})
    grid["chosen"] = False
    grid["repeat"], grid["fold"] = repeat, fold

    pre = TrainingPreprocessor().fit(proteins.iloc[train], clinical.iloc[train])
    ctrain, ptrain = pre.transform(proteins.iloc[train], clinical.iloc[train])
    ctest, ptest = pre.transform(proteins.iloc[test], clinical.iloc[test])
    metric_rows, predictions, selected_rows, eligibility_rows, brier_rows = [], [], [], [], []
    for group in pre.groups_:
        eligibility_rows.append({**context, "protein_group": group})

    def record_predictions(kind, risk, survival, details):
        metrics, brier = prediction_metrics(y[train], y[test], risk, survival)
        metric_rows.append({**context, "model": kind, "n_train": len(train), "events_train": int(y[train]["event"].sum()),
                            "n_test": len(test), "events_test": int(y[test]["event"].sum()), **metrics, **details})
        for i, position in enumerate(test):
            predictions.append({**context, "model": kind, "ID": clinical.index[position],
                                "time": float(y[position]["time"]), "event": bool(y[position]["event"]),
                                "risk_within_fold": float(risk[i]), "survival_12": float(survival[i, 0]),
                                "survival_24": float(survival[i, -1])})
        brier_rows.extend([{**context, "model": kind, "month": float(t), "brier": float(value)}
                           for t, value in zip(TIMES, brier)])

    km = KaplanMeierFitter().fit(y[train]["time"], y[train]["event"])
    km_curve = np.tile(np.asarray(km.predict(TIMES)), (len(test), 1))
    record_predictions("KM", np.zeros(len(test)), km_curve, {"selected_proteins": 0})
    reference = CoxPHSurvivalAnalysis(alpha=0, ties="breslow", n_iter=200).fit(ctrain, y[train])
    reference_survival = np.asarray([function(TIMES) for function in reference.predict_survival_function(ctest)])
    record_predictions("clinical", reference.predict(ctest), reference_survival, {"selected_proteins": 0})

    for kind in ["proteomic", "combined"]:
        Xtrain, penalty, clinical_count = model_matrix(ctrain, ptrain, kind)
        Xtest, _, _ = model_matrix(ctest, ptest, kind)
        remaining = grid.loc[grid["model"].eq(kind)].copy()
        while len(remaining):
            choice = choose_parameters(remaining)
            selected_fraction = float(choice["alpha_fraction"])
            warm_fractions = [value for value in CONFIG["alpha_fractions"] if value >= selected_fraction]
            try:
                estimator, alpha_max, messages = fit_path(Xtrain, y[train], penalty, float(choice["l1_ratio"]),
                                                         fractions=warm_fractions, baseline=True)
                break
            except (ArithmeticError, ValueError, RuntimeError) as error:
                notes.append({**context, "phase": "outer_training_failure", "model": kind,
                              "l1_ratio": float(choice["l1_ratio"]), "alpha_fraction": selected_fraction,
                              "message": f"{type(error).__name__}: {error}"})
                if restored_choices is not None:
                    # Alternatives were not preserved, so recreate the full inner search.
                    return run_outer_fold(repeat, fold, train, test, proteins, clinical, strata)
                remaining = remaining.loc[~(remaining["l1_ratio"].eq(choice["l1_ratio"]) &
                                            remaining["alpha_fraction"].eq(choice["alpha_fraction"]))]
        else:
            raise RuntimeError(f"No converged outer training model for {kind}, repeat {repeat}, fold {fold}")
        grid.loc[grid["model"].eq(kind) & grid["l1_ratio"].eq(choice["l1_ratio"]) &
                 grid["alpha_fraction"].eq(choice["alpha_fraction"]), "chosen"] = True
        notes.extend([{**context, "phase": "outer", "model": kind, "message": message} for message in messages])
        selected_alpha = float(estimator.alphas_[-1])
        coefficients = estimator.coef_[clinical_count:, -1]
        selected = np.abs(coefficients) > 1e-8
        selected_rows.extend([{**context, "model": kind, "protein_group": group, "coef_standardized": float(coef)}
                              for group, coef in zip(pre.groups_, coefficients) if abs(coef) > 1e-8])
        survival = np.asarray([function(TIMES) for function in estimator.predict_survival_function(Xtest, alpha=selected_alpha)])
        record_predictions(kind, estimator.predict(Xtest, alpha=selected_alpha), survival,
                           {"selected_proteins": int(selected.sum()), "l1_ratio": float(choice["l1_ratio"]),
                            "alpha_fraction": selected_fraction, "alpha": selected_alpha,
                            "inner_chosen_uno": float(choice["mean_uno_cindex"])})
    return {"metrics": metric_rows, "predictions": predictions, "selected": selected_rows,
            "eligible": eligibility_rows, "brier": brier_rows, "tuning": grid.to_dict("records"),
            "warnings": notes, "audit": {**context, "outer_train_ids": train_ids, "outer_test_ids": test_ids,
                                          "inner_splits": split_audit}}


def bootstrap_draw(iteration, proteins, clinical, candidates):
    rng = np.random.default_rng(CONFIG["seed"] + 100000 + iteration)
    draw = rng.integers(0, len(clinical), len(clinical))
    copied = clinical.iloc[draw].reset_index(drop=True)
    design = clinical_design(copied)
    rows = []
    for group in candidates:
        values = pd.Series(proteins[group].to_numpy()[draw], index=design.index)
        record = fit_one_protein(group, values, design, adjusted_only=True)
        rows.append({"bootstrap": iteration, **record})
    return rows


def summarize_bootstrap(frame, annotations):
    rows = []
    for group, all_draws in frame.groupby("protein_group"):
        valid = all_draws.loc[all_draws["adjusted_status"].eq("ok")]
        rows.append({"protein_group": group, "PG.Genes": annotations.loc[group, "PG.Genes"],
                     "n_draws": len(all_draws), "n_valid": len(valid),
                     "positive_coef_fraction_valid": float(valid["adjusted_coef"].gt(0).mean()),
                     "nominal_p05_fraction_valid": float(valid["adjusted_p"].lt(0.05).mean()),
                     "HR_median": float(valid["adjusted_HR"].median()),
                     "HR_percentile_025": float(valid["adjusted_HR"].quantile(0.025)),
                     "HR_percentile_975": float(valid["adjusted_HR"].quantile(0.975))})
    return pd.DataFrame(rows)


def calibration_table(predictions):
    averaged = predictions.groupby(["model", "ID"], as_index=False).agg(
        time=("time", "first"), event=("event", "first"), survival_12=("survival_12", "mean"),
        survival_24=("survival_24", "mean"), n_predictions=("repeat", "count"),
    )
    records = []
    for kind, frame in averaged.groupby("model"):
        # Patient IDs break probability ties deterministically, without consulting outcomes.
        frame = frame.sort_values(["survival_24", "ID"]).copy()
        bins = np.array_split(np.arange(len(frame)), 3)
        for number, positions in enumerate(bins, 1):
            subset = frame.iloc[positions]
            km = KaplanMeierFitter().fit(subset["time"], subset["event"])
            ci = km.confidence_interval_survival_function_.loc[km.confidence_interval_survival_function_.index <= 24].iloc[-1]
            records.append({"model": kind, "tertile": number, "n": len(subset), "events": int(subset["event"].sum()),
                            "predicted_survival_24": float(subset["survival_24"].mean()),
                            "observed_KM_survival_24": float(km.predict(24)),
                            "observed_KM_ci_low": float(ci.iloc[0]), "observed_KM_ci_high": float(ci.iloc[1])})
    return averaged, pd.DataFrame(records)


def run_prediction(root, progress=print, use_cache=True):
    root = Path(root)
    out = root / "outputs" / "03_stabilite_prediction"
    out.mkdir(parents=True, exist_ok=True)
    source = root / "Data S1 Discovery Cohort.xlsx"
    candidates_path = root / "outputs" / "02_associations_pronostiques" / "proteines_fdr05_ajustees.csv"
    versions = {name: importlib.metadata.version(name) for name in
                ["scikit-survival", "scikit-learn", "lifelines", "pandas", "numpy", "scipy", "joblib"]}
    preserved_file = out / "parametres_partitions_terminees_avant_reprise.csv"
    provenance_file = out / "provenance_reprise.json"
    preserved_key = sha256(preserved_file) if preserved_file.exists() else None
    key = {"config": CONFIG, "source_sha256": sha256(source), "code_sha256": sha256(__file__),
           "loader_sha256": sha256(root / "src" / "aml_data.py"),
           "association_code_sha256": sha256(root / "src" / "aml_associations.py"),
           "bootstrap_candidates_sha256": sha256(candidates_path), "versions": versions,
           "preserved_inner_parameters_sha256": preserved_key}
    manifest_path = out / "manifest.json"
    if use_cache and manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if old.get("complete") and old.get("cache_key") == key:
            progress("Validation réutilisée : données, protocole et code inchangés.", flush=True)
            return old
    clinical_all = load_clinical(source)
    raw = load_proteome(source, "Unimputed Proteome", clinical_all.index)
    clinical = clinical_all.drop(index=list(EXCLUDED_PATIENTS))
    proteins = raw.values.loc[clinical.index]
    strata = (clinical["Death Event"].astype(str) + "_" + clinical["ELN2017"]).to_numpy()
    if pd.Series(strata).value_counts().min() < CONFIG["outer_folds"]:
        raise ValueError("Insufficient patients for specified joint stratification")
    candidates = pd.read_csv(candidates_path)["protein_group"].tolist()
    restored = {}
    if preserved_file.exists() and provenance_file.exists():
        provenance = json.loads(provenance_file.read_text(encoding="utf-8"))
        prior_config = provenance["inner_config"]
        if provenance["source_sha256"] != key["source_sha256"] or provenance["partial_parameters_sha256"] != preserved_key:
            raise ValueError("Preserved parameter provenance does not match source or parameter table")
        if any(CONFIG[name] != value for name, value in prior_config.items()):
            raise ValueError("Inner protocol changed; preserved choices cannot be reused")
        old = pd.read_csv(preserved_file)
        for (repeat, fold), group in old.loc[old["model"].isin(["proteomic", "combined"])].groupby(["repeat", "fold"]):
            restored[(int(repeat), int(fold))] = {row["model"]: row.to_dict() for _, row in group.iterrows()}
    tasks = []
    for repeat in range(1, CONFIG["outer_repeats"] + 1):
        splitter = StratifiedKFold(CONFIG["outer_folds"], shuffle=True, random_state=CONFIG["seed"] + repeat)
        for fold, (train, test) in enumerate(splitter.split(proteins, strata), 1):
            tasks.append((repeat, fold, train, test))
    progress(f"Validation : {len(clinical)} patients, {len(tasks)} partitions externes ; tout le protéome en entrée.", flush=True)
    collected = []
    checkpoint_dir = out / "checkpoints"
    checkpoint_dir.mkdir(exist_ok=True)
    pending = []
    checkpoint_key = key
    for repeat, fold, train, test in tasks:
        checkpoint = checkpoint_dir / f"repeat_{repeat}_fold_{fold}.json"
        if checkpoint.exists():
            cached = json.loads(checkpoint.read_text(encoding="utf-8"))
            if cached.get("key") == checkpoint_key:
                collected.append(cached["result"])
                continue
        pending.append((repeat, fold, train, test))
    with parallel_config(backend="loky", n_jobs=2, inner_max_num_threads=1):
        generator = Parallel(return_as="generator_unordered")(
            delayed(run_outer_fold)(repeat, fold, train, test, proteins, clinical, strata, restored.get((repeat, fold)))
            for repeat, fold, train, test in pending
        )
        for result in generator:
            collected.append(result)
            checkpoint = checkpoint_dir / f"repeat_{result['audit']['repeat']}_fold_{result['audit']['fold']}.json"
            checkpoint.write_text(json.dumps({"key": checkpoint_key, "result": result}), encoding="utf-8")
            values = {row["model"]: round(row["uno_cindex_36"], 3) for row in result["metrics"]}
            progress(f"Partition {len(collected)}/{len(tasks)} : répétition {result['audit']['repeat']}, "
                     f"pli {result['audit']['fold']}, C-index {values}", flush=True)
            save_csv(pd.DataFrame([row for item in collected for row in item["metrics"]]), out / "cv_progress.csv")
    collected.sort(key=lambda item: (item["audit"]["repeat"], item["audit"]["fold"]))
    tables = {}
    for field, name in [
        ("metrics", "metriques_partitions.csv"), ("predictions", "predictions_hors_apprentissage.csv"),
        ("selected", "proteines_selectionnees_partitions.csv"), ("eligible", "proteines_eligibles_partitions.csv"),
        ("brier", "courbes_brier.csv"), ("tuning", "choix_hyperparametres.csv"), ("warnings", "messages_numeriques.csv"),
    ]:
        frame = pd.DataFrame([row for item in collected for row in item[field]])
        tables[field] = frame
        save_csv(frame, out / name)
    audit = [item["audit"] for item in collected]
    (out / "audit_partitions.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    metrics = tables["metrics"]
    summary = metrics.groupby("model").agg(
        n_partitions=("fold", "count"), cindex_mean=("uno_cindex_36", "mean"),
        cindex_fold_sd=("uno_cindex_36", "std"), brier12_mean=("brier_12", "mean"),
        brier24_mean=("brier_24", "mean"), ibs_mean=("ibs_12_24", "mean"),
        selected_median=("selected_proteins", "median"), selected_min=("selected_proteins", "min"),
        selected_max=("selected_proteins", "max"),
    ).reset_index()
    save_csv(summary, out / "comparaison_modeles.csv")
    repeat_summary = metrics.groupby(["repeat", "model"])[["uno_cindex_36", "brier_12", "brier_24", "ibs_12_24"]].mean().reset_index()
    save_csv(repeat_summary, out / "metriques_par_repetition.csv")
    paired = metrics.pivot(index=["repeat", "fold"], columns="model",
                           values=["uno_cindex_36", "brier_24", "ibs_12_24"])
    comparisons = []
    for kind in ["proteomic", "combined"]:
        for measure in ["uno_cindex_36", "brier_24", "ibs_12_24"]:
            delta = paired[(measure, kind)] - paired[(measure, "clinical")]
            comparisons.append({"model_vs_clinical": kind, "metric": measure, "mean_paired_delta": float(delta.mean()),
                                "fold_delta_min": float(delta.min()), "fold_delta_max": float(delta.max())})
    save_csv(pd.DataFrame(comparisons), out / "differences_appariees.csv")
    averaged, calibration = calibration_table(tables["predictions"])
    save_csv(averaged, out / "predictions_moyennes_patients.csv")
    save_csv(calibration, out / "calibration_24_mois.csv")

    eligibility = tables["eligible"].groupby("protein_group").size().rename("eligible_folds")
    selections = tables["selected"]
    stability = []
    for kind in ["proteomic", "combined"]:
        subset = selections.loc[selections["model"].eq(kind)] if len(selections) else pd.DataFrame()
        counts = subset.groupby("protein_group").size() if len(subset) else pd.Series(dtype=float)
        positive = subset.groupby("protein_group")["coef_standardized"].apply(lambda values: int((values > 0).sum())) if len(subset) else pd.Series(dtype=float)
        for group in proteins.columns:
            count = int(counts.get(group, 0))
            stability.append({"model": kind, "protein_group": group,
                              "PG.Genes": raw.annotations.loc[group, "PG.Genes"],
                              "eligible_folds": int(eligibility.get(group, 0)), "selected_folds": count,
                              "selection_fraction_all_folds": count / len(tasks),
                              "positive_fraction_when_selected": float(positive.get(group, 0) / count) if count else np.nan,
                              "previous_candidate": group in candidates})
    stability = pd.DataFrame(stability).sort_values(["model", "selected_folds", "protein_group"], ascending=[True, False, True])
    save_csv(stability, out / "stabilite_selection_proteines.csv")

    progress(f"Bootstrap conditionnel : {CONFIG['bootstrap_repetitions']} rééchantillonnages des {len(candidates)} candidats.", flush=True)
    bootstrap_rows = []
    with parallel_config(backend="loky", n_jobs=2, inner_max_num_threads=1):
        for start in range(0, CONFIG["bootstrap_repetitions"], 25):
            batches = Parallel()(delayed(bootstrap_draw)(i, proteins, clinical, candidates)
                                 for i in range(start, min(start + 25, CONFIG["bootstrap_repetitions"])))
            bootstrap_rows.extend(row for batch in batches for row in batch)
            progress(f"Bootstrap : {min(start + 25, CONFIG['bootstrap_repetitions'])}/{CONFIG['bootstrap_repetitions']} terminés.", flush=True)
    bootstrap = pd.DataFrame(bootstrap_rows)
    save_csv(bootstrap, out / "bootstrap_candidats_detail.csv")
    bootstrap_summary = summarize_bootstrap(bootstrap, raw.annotations)
    save_csv(bootstrap_summary, out / "bootstrap_candidats_resume.csv")
    save_csv(stability.loc[stability["previous_candidate"]], out / "selection_candidats_precedents.csv")
    if sha256(source) != key["source_sha256"]:
        raise RuntimeError("Source workbook changed during execution")
    manifest = {"complete": True, "cache_key": key, "n_patients": len(clinical),
                "n_events": int(clinical["Death Event"].sum()), "n_outer_partitions": len(tasks),
                "n_outer_predictions": len(tables["predictions"]), "n_bootstrap_draws": CONFIG["bootstrap_repetitions"],
                "n_candidates": len(candidates), "validation_cohort_used": False,
                "n_preserved_completed_inner_choices": len(restored),
                "selection_did_not_use_previous_significant_list": True,
                "fold_dispersion_is_not_confidence_interval": True}
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    progress("Validation et stabilité terminées.", flush=True)
    return manifest
