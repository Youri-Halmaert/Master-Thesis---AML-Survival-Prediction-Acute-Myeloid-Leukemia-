"""Exploratory Cox associations and pathway enrichment in the discovery cohort."""

import csv
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import warnings
import zipfile

from joblib import Parallel, delayed, parallel_config
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError, ConvergenceWarning
from lifelines.statistics import proportional_hazard_test
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from src.aml_data import acquisition_metadata, load_clinical, load_proteome


EXCLUDED_PATIENTS = ("F11", "F86", "F132")
CONFIG = {
    "excluded_patients": list(EXCLUDED_PATIENTS), "maximum_missing_fraction": 0.20,
    "minimum_events": 20, "fdr_threshold": 0.05,
    "primary_missing_policy": "Per-protein complete cases, no imputation",
    "protein_unit": "One observed within-analysis standard deviation, ddof=1",
    "age_unit": "10 years", "eln_reference": "Favorable", "penalizer": 0.0,
    "ties": "Efron", "pathway_minimum_genes": 10, "pathway_maximum_genes": 500,
    "mito_score_minimum_genes": 10, "mito_score_minimum_coverage": 0.80,
    "diagnostic_candidate_limit": 30,
}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_csv(frame, path, index=False):
    frame.to_csv(path, index=index, encoding="utf-8-sig")


def clinical_design(clinical):
    return pd.DataFrame({
        "time": clinical["OS [months]"], "event": clinical["Death Event"],
        "age_10y": clinical["Age at Diagnosis [Years]"] / 10,
        "ELN_Intermediate": clinical["ELN2017"].eq("Intermediate").astype(float),
        "ELN_Adverse": clinical["ELN2017"].eq("Adverse").astype(float),
    }, index=clinical.index)


def fit_cox(frame, variable="protein_z", return_fitter=False, strata=None):
    """Fit an unpenalized Cox model; record, never suppress, numerical problems."""
    result = {"status": "failed", "coef": np.nan, "se": np.nan, "HR": np.nan,
              "HR_low": np.nan, "HR_high": np.nan, "z": np.nan, "p": np.nan,
              "warning": "", "error": ""}
    fitter = None
    captured = []
    try:
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            fitter = CoxPHFitter(penalizer=CONFIG["penalizer"])
            fitter.fit(frame, duration_col="time", event_col="event", strata=strata,
                       fit_options={"precision": 1e-8, "max_steps": 100}, show_progress=False)
        entry = fitter.summary.loc[variable]
        result.update({"coef": float(entry["coef"]), "se": float(entry["se(coef)"]),
                       "HR": float(entry["exp(coef)"]),
                       "HR_low": float(entry["exp(coef) lower 95%"]),
                       "HR_high": float(entry["exp(coef) upper 95%"]),
                       "z": float(entry["z"]), "p": float(entry["p"])})
        numerical_warning = any(issubclass(w.category, (ConvergenceWarning, RuntimeWarning)) for w in captured)
        finite = np.isfinite([result[key] for key in ["coef", "se", "HR", "HR_low", "HR_high", "z", "p"]]).all()
        valid = finite and result["se"] > 0 and 0 <= result["p"] <= 1
        result["status"] = "ok" if valid and not numerical_warning else "warning" if numerical_warning else "invalid"
    except (ConvergenceError, ValueError, np.linalg.LinAlgError, FloatingPointError) as error:
        result["error"] = f"{type(error).__name__}: {error}"
    result["warning"] = " | ".join(f"{w.category.__name__}: {w.message}" for w in captured)
    return (result, fitter) if return_fitter else result


def protein_frame(design, values, adjusted=True):
    columns = list(design.columns) if adjusted else ["time", "event"]
    frame = design[columns].copy()
    frame["protein_z"] = values
    frame = frame.dropna()
    standard_deviation = frame["protein_z"].std(ddof=1)
    if not np.isfinite(standard_deviation) or standard_deviation <= 0:
        raise ValueError("Protein has no finite positive observed variance")
    frame["protein_z"] = (frame["protein_z"] - frame["protein_z"].mean()) / standard_deviation
    return frame, float(standard_deviation)


def fit_one_protein(accession, values, design, adjusted_only=False):
    frame, standard_deviation = protein_frame(design, values)
    result = {"protein_group": accession, "n": len(frame), "events": int(frame["event"].sum()),
              "observed_sd_log2": standard_deviation}
    models = {"adjusted": frame}
    if not adjusted_only:
        models = {"univariate": frame[["time", "event", "protein_z"]], **models}
    for prefix, model_frame in models.items():
        fitted = fit_cox(model_frame)
        result.update({f"{prefix}_{key}": value for key, value in fitted.items()})
    return result


def add_fdr(results, prefix):
    valid = results[f"{prefix}_status"].eq("ok")
    pvalues = results[f"{prefix}_p"].where(valid, 1.0).fillna(1.0).to_numpy()
    results[f"{prefix}_q"] = false_discovery_control(pvalues, method="bh")
    results[f"{prefix}_significant"] = valid & results[f"{prefix}_q"].lt(CONFIG["fdr_threshold"])
    return results


class _TableParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows, self.row, self.cell = [], None, None

    def handle_starttag(self, tag, attributes):
        if tag == "tr":
            self.row = []
        elif tag in ["td", "th"] and self.row is not None:
            self.cell = []

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag):
        if tag in ["td", "th"] and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif tag == "tr" and self.row is not None:
            self.rows.append(self.row)
            self.row = None


def read_references(directory):
    parser = _TableParser()
    parser.feed((directory / "Human.MitoCarta3.0.html").read_text(encoding="utf-8"))
    rows = [row for row in parser.rows if len(row) == 8 and row[0] != "Symbol"]
    inventory = pd.DataFrame(rows, columns=["gene", "description", "synonyms", "maestro",
                                           "evidence", "compartment", "pathways", "tissues"])
    inventory = inventory.drop_duplicates("gene")
    if len(inventory) != 1136:
        raise ValueError(f"MitoCarta inventory parsing: expected 1136 genes, got {len(inventory)}")
    with (directory / "Human.MitoPathways3.0.gmx").open(encoding="utf-8-sig") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    mito_pathways = {}
    for column, name in enumerate(rows[0]):
        genes = {row[column].strip() for row in rows[2:] if len(row) > column and row[column].strip()}
        mito_pathways[name] = genes
    if len(mito_pathways) != 149:
        raise ValueError("Unexpected MitoPathways column count")
    reactome = {}
    with zipfile.ZipFile(directory / "ReactomePathways.gmt.zip") as archive:
        files = [name for name in archive.namelist() if name.endswith(".gmt")]
        if len(files) != 1:
            raise ValueError("Unexpected Reactome GMT archive")
        for line in archive.read(files[0]).decode("utf-8-sig").splitlines():
            tokens = line.rstrip().split("\t")
            if len(tokens) >= 3 and tokens[1].startswith("R-HSA-"):
                reactome[tokens[1]] = {"name": tokens[0], "genes": set(tokens[2:]) - {""}}
    if not reactome:
        raise ValueError("No human Reactome pathways parsed")
    return inventory, mito_pathways, reactome


def representative_genes(results):
    """Choose one accession group per unambiguous gene without consulting survival."""
    frame = results.copy()
    frame["gene"] = frame["PG.Genes"].fillna("").str.strip()
    frame = frame.loc[frame["gene"].ne("") & ~frame["gene"].str.contains(";", regex=False)]
    frame = frame.sort_values(["missing_fraction", "protein_group"], kind="stable")
    return frame.drop_duplicates("gene").sort_values("gene").reset_index(drop=True)


def enrichment(gene_results, references):
    universe = set(gene_results["gene"])
    signatures = {
        "all": set(gene_results.loc[gene_results["adjusted_significant"], "gene"]),
        "higher_hazard": set(gene_results.loc[gene_results["adjusted_significant"] & gene_results["adjusted_coef"].gt(0), "gene"]),
        "lower_hazard": set(gene_results.loc[gene_results["adjusted_significant"] & gene_results["adjusted_coef"].lt(0), "gene"]),
    }
    records = []
    for direction, signature in signatures.items():
        for collection, pathway_id, name, genes in references:
            measured = genes & universe
            if not CONFIG["pathway_minimum_genes"] <= len(measured) <= CONFIG["pathway_maximum_genes"]:
                continue
            overlap = measured & signature
            p = float(hypergeom.sf(len(overlap) - 1, len(universe), len(measured), len(signature))) if signature else 1.0
            expected = len(measured) * len(signature) / len(universe)
            records.append({"collection": collection, "pathway_id": pathway_id, "pathway": name,
                            "direction": direction, "universe_n": len(universe), "signature_n": len(signature),
                            "measured_genes_n": len(measured), "overlap_n": len(overlap),
                            "fold_enrichment": len(overlap) / expected if expected else np.nan,
                            "p": p, "overlap_genes": ";".join(sorted(overlap))})
    frame = pd.DataFrame(records)
    # One family covers both databases and all three directional analyses.
    frame["q"] = false_discovery_control(frame["p"].to_numpy(), method="bh")
    frame["significant"] = frame["q"].lt(CONFIG["fdr_threshold"]) & frame["overlap_n"].ge(3)
    return frame.sort_values(["q", "p", "pathway_id", "direction"]).reset_index(drop=True)


def mitochondrial_scores(matrix, design, gene_results, inventory, mito_pathways):
    gene_to_group = dict(zip(gene_results["gene"], gene_results["protein_group"]))
    gene_matrix = matrix[[gene_to_group[gene] for gene in gene_to_group]].copy()
    gene_matrix.columns = list(gene_to_group)
    zscores = (gene_matrix - gene_matrix.mean()) / gene_matrix.std(ddof=1)
    sets = {"MitoCarta3_all": set(inventory["gene"]), **mito_pathways}
    records, score_columns = [], {}
    for name, genes in sets.items():
        members = sorted(set(gene_matrix.columns) & genes)
        if len(members) < CONFIG["mito_score_minimum_genes"]:
            continue
        coverage = zscores[members].notna().mean(axis=1)
        score = zscores[members].mean(axis=1).where(coverage.ge(CONFIG["mito_score_minimum_coverage"]))
        score_columns[name] = score
        try:
            fitted = fit_one_protein(name, score, design, adjusted_only=True)
        except ValueError as error:
            fitted = {"protein_group": name, "n": int(score.notna().sum()), "events": 0,
                      "adjusted_status": "invalid", "adjusted_error": str(error),
                      "adjusted_warning": "",
                      **{f"adjusted_{key}": np.nan for key in
                         ["coef", "se", "HR", "HR_low", "HR_high", "z", "p"]}}
        fitted.update({"pathway": name, "measured_genes_n": len(members),
                       "genes": ";".join(members), "minimum_patient_coverage": CONFIG["mito_score_minimum_coverage"]})
        records.append(fitted)
    results = add_fdr(pd.DataFrame(records), "adjusted")
    return results.sort_values(["adjusted_q", "adjusted_p"]), pd.DataFrame(score_columns)


def run_analysis(root, progress=print, use_cache=True):
    root = Path(root)
    out = root / "outputs" / "02_associations_pronostiques"
    out.mkdir(parents=True, exist_ok=True)
    source = root / "Data S1 Discovery Cohort.xlsx"
    references_dir = root / "data" / "references"
    reference_names = ["Human.MitoCarta3.0.html", "Human.MitoPathways3.0.gmx", "ReactomePathways.gmt.zip"]
    reference_hashes = {name: sha256(references_dir / name) for name in reference_names}
    key = {"config": CONFIG, "source_sha256": sha256(source), "code_sha256": sha256(__file__),
           "loader_sha256": sha256(root / "src" / "aml_data.py"), "reference_sha256": reference_hashes}
    manifest_path = out / "manifest.json"
    if use_cache and manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if old.get("cache_key") == key and old.get("complete"):
            progress("Résultats réutilisés : sources, protocole, code et références inchangés.", flush=True)
            return old

    clinical_all = load_clinical(source)
    raw = load_proteome(source, "Unimputed Proteome", clinical_all.index)
    published = load_proteome(source, "Imputed Proteome", clinical_all.index)
    clinical = clinical_all.drop(index=list(EXCLUDED_PATIENTS))
    matrix = raw.values.loc[clinical.index]
    design = clinical_design(clinical)
    missing = matrix.isna().mean()
    variances = matrix.var(ddof=1)
    event_observations = matrix.notna().mul(design["event"], axis=0).sum()
    eligible = missing.le(CONFIG["maximum_missing_fraction"]) & variances.gt(0) & event_observations.ge(CONFIG["minimum_events"])
    filter_table = raw.annotations.copy()
    filter_table["missing_fraction"] = missing
    filter_table["n_observed"] = matrix.notna().sum()
    filter_table["events_observed"] = event_observations
    filter_table["variance"] = variances
    filter_table["eligible"] = eligible
    save_csv(filter_table, out / "filtrage_proteines.csv", index=True)
    save_csv(pd.DataFrame({"ID": clinical_all.index, "retained": ~clinical_all.index.isin(EXCLUDED_PATIENTS)}), out / "selection_patients.csv")
    baseline = CoxPHFitter(penalizer=0).fit(design, "time", "event", fit_options={"precision": 1e-8})
    save_csv(baseline.summary.rename_axis("variable"), out / "cox_reference_clinique.csv", index=True)
    baseline_ph = proportional_hazard_test(baseline, design, time_transform="rank").summary
    baseline_ph["q"] = false_discovery_control(baseline_ph["p"].to_numpy(), method="bh")
    save_csv(baseline_ph.rename_axis("variable"), out / "diagnostic_ph_reference.csv", index=True)

    groups = list(matrix.columns[eligible])
    progress(f"Cohorte : {len(clinical)} patients, {int(design['event'].sum())} décès ; {len(groups)} groupes éligibles.", flush=True)
    records = []
    with parallel_config(backend="loky", n_jobs=2, inner_max_num_threads=1):
        for start in range(0, len(groups), 250):
            chunk = groups[start:start + 250]
            records.extend(Parallel()(delayed(fit_one_protein)(group, matrix[group], design) for group in chunk))
            save_csv(pd.DataFrame(records), out / "cox_progress.csv")
            progress(f"Cox univarié et ajusté : {len(records)}/{len(groups)} groupes terminés.", flush=True)
    results = pd.DataFrame(records).merge(filter_table.reset_index(), on="protein_group", validate="one_to_one")
    results = add_fdr(add_fdr(results, "univariate"), "adjusted")
    results = results.sort_values(["adjusted_q", "adjusted_p", "protein_group"]).reset_index(drop=True)
    candidates = results.loc[results["adjusted_status"].eq("ok")].head(CONFIG["diagnostic_candidate_limit"])
    diagnostics, sensitivity = [], []
    all_design = clinical_design(clinical_all)
    sessions = acquisition_metadata(raw.acquisitions)["date_acquisition"]
    progress(f"Diagnostics et sensibilités : {len(candidates)} associations les mieux classées.", flush=True)
    for group in candidates["protein_group"]:
        frame, _ = protein_frame(design, matrix[group])
        fitted, fitter = fit_cox(frame, return_fitter=True)
        if fitted["status"] == "ok":
            ph = proportional_hazard_test(fitter, frame, time_transform="rank").summary
            for variable, row in ph.iterrows():
                diagnostics.append({"protein_group": group, "variable": variable,
                                    "ph_p": float(row["p"]), "ph_statistic": float(row["test_statistic"])})
        if group in published.values:
            record = fit_one_protein(group, published.values.loc[clinical.index, group], design, adjusted_only=True)
            record["scenario"] = "published_imputation_174"
            sensitivity.append(record)
        record = fit_one_protein(group, raw.values[group], all_design, adjusted_only=True)
        record["scenario"] = "complete_cases_177"
        sensitivity.append(record)
        stratified = frame.assign(session=sessions.reindex(frame.index))
        record = fit_cox(stratified, strata="session")
        sensitivity.append({"protein_group": group, "scenario": "acquisition_strata_174",
                            "n": len(stratified), "events": int(stratified["event"].sum()),
                            **{f"adjusted_{key}": value for key, value in record.items()}})
    diagnostics = pd.DataFrame(diagnostics)
    diagnostics["ph_q_diagnostic_family"] = false_discovery_control(diagnostics["ph_p"].to_numpy(), method="bh")
    save_csv(diagnostics, out / "diagnostics_risques_proportionnels.csv")
    sensitivity = pd.DataFrame(sensitivity)
    sensitivity = sensitivity.merge(results[["protein_group", "adjusted_coef", "adjusted_q"]].rename(
        columns={"adjusted_coef": "primary_coef", "adjusted_q": "primary_q"}), on="protein_group", validate="many_to_one")
    sensitivity["same_sign"] = np.sign(sensitivity["adjusted_coef"]) == np.sign(sensitivity["primary_coef"])
    save_csv(sensitivity, out / "sensibilites_candidats.csv")
    ph_protein = diagnostics.loc[diagnostics["variable"].eq("protein_z"), ["protein_group", "ph_p", "ph_q_diagnostic_family"]]
    results = results.merge(ph_protein, on="protein_group", how="left", validate="one_to_one")
    results["ph_checked"] = results["ph_p"].notna()
    save_csv(results, out / "cox_toutes_proteines.csv")
    save_csv(results.loc[results["adjusted_significant"]], out / "proteines_fdr05_ajustees.csv")
    save_csv(results.loc[results["univariate_significant"]], out / "proteines_fdr05_univariees.csv")

    inventory, mito_pathways, reactome = read_references(references_dir)
    genes = representative_genes(results)
    genes["mitocarta3"] = genes["gene"].isin(inventory["gene"])
    save_csv(genes, out / "genes_representants.csv")
    sets = [("MitoCarta3", "MitoCarta3_all", "Ensemble MitoCarta3", set(inventory["gene"]))]
    sets += [("MitoPathways3", name, name, members) for name, members in mito_pathways.items()]
    sets += [("Reactome", identifier, entry["name"], entry["genes"]) for identifier, entry in reactome.items()]
    pathway_results = enrichment(genes, sets)
    save_csv(pathway_results, out / "enrichissements_voies.csv")
    save_csv(pathway_results.loc[pathway_results["significant"]], out / "voies_fdr05.csv")
    score_results, scores = mitochondrial_scores(matrix, design, genes, inventory, mito_pathways)
    save_csv(score_results, out / "cox_scores_mitochondriaux.csv")
    save_csv(scores, out / "scores_mitochondriaux_patients.csv", index=True)
    manifest = {
        "complete": True, "cache_key": key, "n_patients": len(clinical), "n_events": int(design["event"].sum()),
        "n_protein_groups_tested": len(groups), "univariate_significant": int(results["univariate_significant"].sum()),
        "adjusted_significant": int(results["adjusted_significant"].sum()),
        "univariate_nonvalid": int(results["univariate_status"].ne("ok").sum()),
        "adjusted_nonvalid": int(results["adjusted_status"].ne("ok").sum()),
        "n_gene_representatives": len(genes), "n_enrichment_tests": len(pathway_results),
        "n_enrichments_fdr05": int(pathway_results["significant"].sum()),
        "n_mito_score_tests": len(score_results), "n_mito_scores_fdr05": int(score_results["adjusted_significant"].sum()),
        "validation_cohort_used": False, "diagnostic_candidates_n": len(candidates),
        "reference_urls": {
            "Human.MitoCarta3.0.html": "https://sites.broadinstitute.org/mitocarta/human-mitocarta30",
            "Human.MitoPathways3.0.gmx": "https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitopathways3.0.gmx_.txt",
            "ReactomePathways.gmt.zip": "https://reactome.org/download/current/ReactomePathways.gmt.zip",
        },
    }
    if sha256(source) != key["source_sha256"]:
        raise RuntimeError("Source workbook changed during analysis")
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    progress(f"Terminé : {manifest['adjusted_significant']} associations ajustées à FDR < 5 %.", flush=True)
    return manifest
