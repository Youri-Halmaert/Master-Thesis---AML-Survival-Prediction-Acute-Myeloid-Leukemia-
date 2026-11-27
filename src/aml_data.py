"""Read-only loading of the discovery cohort, with explicit schema checks."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd


ANNOTATION_COLUMNS = [
    "PG.ProteinAccessions", "PG.Genes", "PG.UniProtIds", "PG.ProteinNames"
]
NUMERIC_CLINICAL = [
    "Age at Diagnosis [Years]", "Peripheral Blasts [%]", "Bone marrow Blasts [%]",
    "FLT3ITD VAF", "Induction cycles [n]", "Death Event", "OS [months]",
    "Relapse Event", "RFS [months]",
]
MISSING_NUMERIC = {"", "nan", "NaN", "NA", "N/A", "<NA>"}


def numeric_strict(frame: pd.DataFrame, context: str) -> pd.DataFrame:
    """Accept documented missing tokens, reject all other nonnumeric values."""
    normalized = frame.map(
        lambda value: np.nan
        if value is None or (isinstance(value, str) and value.strip() in MISSING_NUMERIC)
        else value
    )
    result = normalized.apply(pd.to_numeric, errors="coerce")
    invalid = normalized.notna() & result.isna()
    if invalid.to_numpy().any():
        positions = np.argwhere(invalid.to_numpy())[:5]
        examples = [(str(frame.index[i]), str(frame.columns[j]), str(frame.iloc[i, j]))
                    for i, j in positions]
        raise ValueError(f"{context}: unexpected nonnumeric values: {examples}")
    values = result.to_numpy(dtype=float)
    if np.isinf(values).any():
        raise ValueError(f"{context}: infinite numeric values")
    return result.astype(float)


def load_clinical(path: Path) -> pd.DataFrame:
    frame = pd.read_excel(path, sheet_name="Clinical Characteristics", engine="openpyxl")
    frame.columns = frame.columns.str.strip()
    if frame.columns.duplicated().any():
        raise ValueError("Duplicate clinical column labels")
    required = {"ID", "Sex", "ELN2017", *NUMERIC_CLINICAL}
    if missing := required.difference(frame.columns):
        raise ValueError(f"Missing clinical columns: {sorted(missing)}")
    if frame["ID"].isna().any() or frame["ID"].duplicated().any():
        raise ValueError("Missing or duplicated patient identifiers")
    frame["ID"] = frame["ID"].astype(str).str.strip()
    if frame["ID"].eq("").any() or frame["ID"].duplicated().any():
        raise ValueError("Invalid patient identifiers after whitespace normalization")
    frame = frame.set_index("ID")
    frame[NUMERIC_CLINICAL] = numeric_strict(frame[NUMERIC_CLINICAL], "Clinical data")
    if frame[["OS [months]", "Death Event"]].isna().any().any():
        raise ValueError("Incomplete survival outcome; an explicit exclusion policy is required")
    if not frame["Death Event"].isin([0, 1]).all():
        raise ValueError("Death Event must be 0 or 1")
    if not frame["OS [months]"].gt(0).all():
        raise ValueError("Overall survival times must be strictly positive")
    frame["Death Event"] = frame["Death Event"].astype(int)
    for column in ["Peripheral Blasts [%]", "Bone marrow Blasts [%]"]:
        if not frame[column].dropna().between(0, 100).all():
            raise ValueError(f"{column}: values outside [0, 100]")
    if not frame["Age at Diagnosis [Years]"].dropna().between(0, 120).all():
        raise ValueError("Implausible age; inspect the source")
    if not frame["ELN2017"].isin(["Favorable", "Intermediate", "Adverse"]).all():
        raise ValueError("Missing or unexpected ELN2017 category")
    if not frame["Sex"].isin(["f", "m"]).all():
        raise ValueError("Missing or unexpected sex category")
    return frame


@dataclass
class Proteome:
    values: pd.DataFrame  # patients x protein groups
    annotations: pd.DataFrame  # protein groups x original metadata
    acquisitions: pd.Series  # patients x acquisition filename
    sheet: str


def load_proteome(path: Path, sheet: str, patient_ids: pd.Index) -> Proteome:
    raw = pd.read_excel(path, sheet_name=sheet, header=0, dtype=object,
                        keep_default_na=False, engine="openpyxl")
    if raw.columns.duplicated().any():
        raise ValueError(f"{sheet}: duplicate column labels")
    if not set(ANNOTATION_COLUMNS).issubset(raw.columns):
        raise ValueError(f"{sheet}: protein annotation columns not found")
    sample_columns = [column for column in raw.columns if column not in ANNOTATION_COLUMNS]
    if set(sample_columns) != set(patient_ids):
        raise ValueError(
            f"{sheet}: patient mismatch; missing={set(patient_ids)-set(sample_columns)}, "
            f"extra={set(sample_columns)-set(patient_ids)}"
        )
    # The first row after the header is technical metadata, not a protein.
    if not raw.iloc[0][ANNOTATION_COLUMNS].eq("").all():
        raise ValueError(f"{sheet}: unexpected acquisition row annotations")
    acquisitions = raw.iloc[0][sample_columns].astype(str).reindex(patient_ids)
    if not acquisitions.str.contains(r"\.raw", regex=True).all():
        raise ValueError(f"{sheet}: acquisition filenames are not in the expected row")
    protein_rows = raw.iloc[1:].copy()
    accessions = protein_rows["PG.ProteinAccessions"].astype(str).str.strip()
    if accessions.eq("").any() or accessions.duplicated().any():
        raise ValueError(f"{sheet}: missing or duplicated protein accession groups")
    protein_rows.index = pd.Index(accessions, name="protein_group")
    annotations = protein_rows[ANNOTATION_COLUMNS].copy()
    matrix = numeric_strict(protein_rows[sample_columns], sheet).T.reindex(patient_ids)
    matrix.index.name = "ID"
    if matrix.shape[1] != len(annotations) or not matrix.columns.equals(annotations.index):
        raise ValueError(f"{sheet}: annotations and measurements are misaligned")
    return Proteome(matrix, annotations, acquisitions, sheet)


CLINICAL_DEFINITIONS = {
    "ID": ("Identifiant pseudonymisé du patient", "Identifiant", "Sans unité", "Clé d'appariement"),
    "Sex": ("Sexe renseigné dans le classeur", "Diagnostic", "f / m", "Covariable descriptive"),
    "Age at Diagnosis [Years]": ("Âge au diagnostic", "Diagnostic", "Années", "Référence clinique"),
    "Peripheral Blasts [%]": ("Proportion de blastes dans le sang périphérique", "Diagnostic", "%", "Covariable clinique"),
    "Bone marrow Blasts [%]": ("Proportion de blastes dans la moelle", "Diagnostic", "%", "Covariable clinique"),
    "Precursor": ("Origine de la LAM : de novo, secondaire ou liée au traitement", "Diagnostic", "Catégorie", "Covariable clinique"),
    "Karyotype": ("Description cytogénétique", "Diagnostic", "Texte", "Annotation clinique"),
    "NPM1": ("Statut NPM1", "Diagnostic", "WT / Mut", "Covariable génomique"),
    "FLT3": ("Statut FLT3", "Diagnostic", "WT / ITD / TKD", "Covariable génomique"),
    "FLT3ITD VAF": ("Mesure associée à FLT3-ITD ; définition de VAF/ratio à confirmer", "Diagnostic", "À confirmer", "Absence conditionnelle possible ; valeurs > 1 à vérifier"),
    "ELN2017": ("Classe de risque ELN publiée avec la cohorte", "Diagnostic", "Favorable / Intermediate / Adverse", "Référence clinique"),
    "FAB": ("Classe morphologique French-American-British", "Diagnostic", "Catégorie", "Covariable descriptive"),
    "Induction cycles [n]": ("Nombre de cycles effectivement reçus", "Après traitement", "Nombre", "Exclure d'une prédiction au diagnostic"),
    "Day 15 bone marrow blasts": ("Statut de clairance des blastes à J15", "Après traitement", "Catégorie", "Exclure d'une prédiction au diagnostic"),
    "CR1": ("Obtention d'une première rémission complète", "Après traitement", "CR1 / no CR1", "Exclure d'une prédiction au diagnostic"),
    "Allogeneic HSCT": ("Greffe allogénique réalisée pendant la prise en charge", "Après traitement", "Transplant / non Transplant", "Exclure d'une prédiction au diagnostic"),
    "Death Event": ("Décès observé (1), observation censurée (0)", "Issue", "0 / 1", "Cible de survie ; jamais une entrée"),
    "OS [months]": ("Du diagnostic au décès ou au dernier suivi", "Issue", "Mois", "Durée observée ; cible de survie"),
    "Relapse Event": ("Indicateur de rechute publié", "Issue", "0 / 1", "Issue secondaire ; vérifier la population éligible"),
    "Relapse Date": ("Date de rechute si une rechute a été observée", "Issue", "Date", "Absence souvent structurelle"),
    "RFS [months]": ("Survie sans rechute des patients ayant obtenu une rémission", "Issue", "Mois", "Issue secondaire ; absences souvent structurelles"),
}


def clinical_dictionary(clinical: pd.DataFrame) -> pd.DataFrame:
    frame = clinical.reset_index()
    records = []
    for column in frame:
        if column not in CLINICAL_DEFINITIONS:
            raise ValueError(f"No definition for clinical variable {column}")
        definition, moment, unit, role = CLINICAL_DEFINITIONS[column]
        values = frame[column]
        records.append({
            "variable": column, "definition": definition, "moment": moment,
            "unite_codage": unit, "role": role, "type_charge": str(values.dtype),
            "n_manquants": int(values.isna().sum()),
            "pct_manquants": float(values.isna().mean() * 100),
            "n_valeurs_distinctes": int(values.nunique()),
        })
    return pd.DataFrame(records)


def acquisition_metadata(acquisitions: pd.Series) -> pd.DataFrame:
    # Filename dates indicate technical acquisition sessions, not diagnosis dates.
    return pd.DataFrame({
        "acquisition": acquisitions,
        "date_acquisition": acquisitions.str.extract(r"(20\d{6})", expand=False),
        "instrument": acquisitions.str.extract(r"_(QX\d+)_", expand=False),
    }, index=acquisitions.index)
