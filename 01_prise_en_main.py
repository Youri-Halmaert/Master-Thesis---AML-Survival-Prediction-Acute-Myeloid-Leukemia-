# %% [markdown]
# # Prise en main de la cohorte de découverte
#
# **Question de cette première analyse :** les données sont-elles correctement
# structurées et que peut-on décrire avant de chercher des protéines pronostiques ?
#
# Ce notebook lit uniquement **Data S1 Discovery Cohort.xlsx**. Il présente les
# variables, vérifie l'appariement des patients, décrit les valeurs manquantes et
# estime la survie en tenant compte de la censure. Les fichiers sources sont conservés.
# La cohorte de validation n'est pas utilisée pour sélectionner des paramètres.
#
# Les analyses sont descriptives. Aucun modèle prédictif ni classement de protéines
# pronostiques n'est produit à cette étape. Les figures sont enregistrées dans
# `outputs/01_prise_en_main/figures`, les tableaux et la synthèse dans le dossier parent.

# %%
from pathlib import Path
import hashlib
import importlib.metadata
import json
import platform
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from IPython.display import Image, Markdown, display
from lifelines import KaplanMeierFitter
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler

ROOT = Path.cwd()
if not (ROOT / "Data S1 Discovery Cohort.xlsx").exists():
    matches = [parent for parent in ROOT.parents
               if (parent / "Data S1 Discovery Cohort.xlsx").exists()]
    if not matches:
        raise FileNotFoundError("Ouvrir ce notebook depuis le dossier du projet.")
    ROOT = matches[0]
sys.path.insert(0, str(ROOT))
from src.aml_data import (
    ANNOTATION_COLUMNS, acquisition_metadata, clinical_dictionary,
    load_clinical, load_proteome,
)

SOURCE = ROOT / "Data S1 Discovery Cohort.xlsx"
OUT = ROOT / "outputs" / "01_prise_en_main"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
RANDOM_STATE = 42

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 180, "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.grid": True, "grid.alpha": 0.2,
})
pd.set_option("display.max_columns", 12)


def save_table(frame, filename, index=False):
    frame.to_csv(OUT / filename, index=index, encoding="utf-8-sig")


def show_figure(fig, filename):
    fig.savefig(FIG / filename, bbox_inches="tight", facecolor="white")
    display(Image(filename=str(FIG / filename)))
    plt.close(fig)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


source_hash = sha256(SOURCE)
packages = ["pandas", "numpy", "scipy", "matplotlib", "openpyxl", "lifelines",
            "scikit-learn", "nbformat", "nbclient", "ipykernel"]
versions = {package: importlib.metadata.version(package) for package in packages}
display(pd.Series(versions, name="Version utilisée").to_frame())

# %% [markdown]
# ## 1. Structure du classeur et chargement
#
# Dans le protéome de découverte, **la première colonne est le patient F103**.
# Les quatre dernières colonnes contiennent les annotations protéiques. La deuxième
# ligne Excel contient les noms techniques d'acquisition, pas des abondances.
#
# Chaque matrice ci-dessous a **des patients en lignes et des groupes de protéines
# en colonnes**. Les accessions servent de clés, plutôt que les noms de gènes :
# plusieurs protéines ou isoformes peuvent partager une annotation de gène.
# Les données sont déjà transformées en log2 ; aucun second logarithme n'est appliqué.

# %%
with pd.ExcelFile(SOURCE, engine="openpyxl") as workbook:
    sheet_names = workbook.sheet_names
    cover = pd.read_excel(workbook, sheet_name="Cover Sheet", header=None)
display(pd.DataFrame({"Feuille": sheet_names}))
display(cover.rename(columns={0: "Description publiée"}))

clinical = load_clinical(SOURCE)
raw = load_proteome(SOURCE, "Unimputed Proteome", clinical.index)
imputed = load_proteome(SOURCE, "Imputed Proteome", clinical.index)
X_raw = raw.values
X_published = imputed.values
annotations = raw.annotations
acquisitions = acquisition_metadata(raw.acquisitions)

assert X_raw.index.equals(clinical.index)
assert X_published.index.equals(clinical.index)
assert "F103" in X_raw.index and "F103" in X_published.index
assert not set(ANNOTATION_COLUMNS).intersection(X_raw.index)
assert X_raw.columns.is_unique and X_raw.index.is_unique
assert not X_published.isna().any().any(), "Le fichier annoncé imputé contient des absences."

# Check numeric alignment independently against two cells in the source layout.
anchor_rows = pd.read_excel(SOURCE, sheet_name="Unimputed Proteome", header=None,
                           nrows=3, keep_default_na=False, engine="openpyxl")
anchor_group = str(anchor_rows.iloc[2, -4])
anchors = []
for position in [0, 1]:
    patient = str(anchor_rows.iloc[0, position])
    source_value = float(anchor_rows.iloc[2, position])
    loaded_value = float(X_raw.loc[patient, anchor_group])
    assert np.isclose(source_value, loaded_value, rtol=0, atol=1e-10)
    anchors.append({"Patient": patient, "Accession": anchor_group,
                    "Valeur_classeur": source_value, "Valeur_chargee": loaded_value})
save_table(pd.DataFrame(anchors), "verification_valeurs_reference.csv")

inventory = pd.DataFrame([
    {"Table": "Clinique", "Lignes": len(clinical), "Colonnes": clinical.shape[1],
     "Une ligne représente": "Un patient", "Unité": "Selon la variable"},
    {"Table": "Protéome non imputé", "Lignes": len(X_raw), "Colonnes": X_raw.shape[1],
     "Une ligne représente": "Un patient", "Unité": "Intensité log2"},
    {"Table": "Protéome imputé publié", "Lignes": len(X_published), "Colonnes": X_published.shape[1],
     "Une ligne représente": "Un patient", "Unité": "Intensité log2"},
    {"Table": "Annotations du protéome non imputé", "Lignes": len(annotations),
     "Colonnes": annotations.shape[1], "Une ligne représente": "Un groupe de protéines",
     "Unité": "Identifiants et noms"},
])
display(inventory)
save_table(inventory, "inventaire.csv")
display(clinical.head(3))
display(X_raw.iloc[:3, :5])
display(annotations.head(3))

# %% [markdown]
# ## 2. Dictionnaire et disponibilité au diagnostic
#
# Les variables de réponse au traitement et la greffe réalisée plus tard ne seront
# pas des entrées pour prédire au diagnostic. `Death Event` et `OS [months]`
# constituent ensemble la cible. Les annotations techniques ne sont pas des patients.
#
# Les informations de diagnostic sont celles enregistrées pour la cohorte : leur
# disponibilité immédiate en pratique clinique devra être discutée avec le tuteur.

# %%
dictionary = clinical_dictionary(clinical)
display(dictionary[["variable", "definition", "moment", "unite_codage", "role", "n_manquants"]])
save_table(dictionary, "dictionnaire_clinique.csv")

protein_dictionary = pd.DataFrame([
    ["Mesure protéomique", "Abondance préthérapeutique publiée en intensité log2", "Diagnostic"],
    ["PG.ProteinAccessions", "Clé du groupe ; plusieurs accessions séparées par ; possibles", "Annotation"],
    ["PG.Genes", "Symboles de gènes ; valeurs absentes ou multiples possibles", "Annotation"],
    ["PG.UniProtIds", "Identifiants UniProt publiés", "Annotation"],
    ["PG.ProteinNames", "Noms protéiques publiés", "Annotation"],
    ["Nom d'acquisition", "Fichier technique .raw de la ligne 2 du classeur", "Technique"],
    ["Date d'acquisition extraite", "Date contenue dans le nom technique ; ce n'est pas le diagnostic", "Technique"],
], columns=["Champ", "Définition", "Nature"])
display(protein_dictionary)
save_table(protein_dictionary, "dictionnaire_proteome.csv")

# %% [markdown]
# ## 3. Contrôles cliniques et absences conditionnelles
#
# Les assertions du chargement arrêtent l'analyse si les identifiants ne sont pas
# uniques, si des valeurs numériques inattendues apparaissent, ou si la cible de
# survie est invalide. Les anomalies à interpréter sont ensuite signalées sans
# correction arbitraire. Une absence peut être structurelle, par exemple pour une
# date de rechute lorsqu'aucune rechute n'est observée.

# %%
missing_clinical = dictionary[["variable", "n_manquants", "pct_manquants"]].copy()
display(missing_clinical.loc[missing_clinical["n_manquants"] > 0])
save_table(missing_clinical, "valeurs_manquantes_cliniques.csv")

flt3_missing = clinical.groupby("FLT3", observed=True).agg(
    n_patients=("FLT3ITD VAF", "size"),
    n_renseignes=("FLT3ITD VAF", "count"),
    minimum=("FLT3ITD VAF", "min"), maximum=("FLT3ITD VAF", "max"),
)
flt3_missing["n_manquants"] = flt3_missing["n_patients"] - flt3_missing["n_renseignes"]
display(flt3_missing)
save_table(flt3_missing, "disponibilite_flt3_par_statut.csv", index=True)

rfs_availability = clinical.groupby("CR1", observed=True).agg(
    n_patients=("RFS [months]", "size"), n_rfs_renseignes=("RFS [months]", "count")
)
display(rfs_availability)
save_table(rfs_availability, "disponibilite_rfs_par_remission.csv", index=True)

checks = pd.DataFrame([
    ["Identifiants cliniques uniques", bool(clinical.index.is_unique), len(clinical)],
    ["Appariement non imputé complet", bool(X_raw.index.equals(clinical.index)), len(X_raw)],
    ["Appariement imputé complet", bool(X_published.index.equals(clinical.index)), len(X_published)],
    ["F103 conservé dans les deux matrices", "F103" in X_raw.index and "F103" in X_published.index, 1],
    ["Cible OS / décès complète", not clinical[["OS [months]", "Death Event"]].isna().any().any(), len(clinical)],
    ["Décès codés 0 ou 1", bool(clinical["Death Event"].isin([0, 1]).all()), len(clinical)],
    ["Durées OS strictement positives", bool(clinical["OS [months]"].gt(0).all()), len(clinical)],
    ["Protéome imputé complet", not X_published.isna().any().any(), X_published.size],
], columns=["Contrôle", "Valide", "Nombre vérifié"])
assert checks["Valide"].all()
display(checks)
save_table(checks, "controles_integrite.csv")

issues = [
    {"Point": "FLT3ITD VAF au-dessus de 1",
     "Nombre": int(clinical["FLT3ITD VAF"].gt(1).sum()),
     "Interprétation": "Confirmer VAF versus ratio allélique avant usage ; ne pas borner automatiquement."},
    {"Point": "Groupes sans symbole de gène", "Nombre": int(annotations["PG.Genes"].eq("").sum()),
     "Interprétation": "Conserver l'accession ; ne pas compter ces lignes comme des gènes nommés."},
    {"Point": "Groupes sans mesure observée", "Nombre": int(X_raw.isna().all(axis=0).sum()),
     "Interprétation": "Exclure des analyses demandant une mesure observée ; conserver la trace."},
    {"Point": "Patients avec plus de 50 % de mesures absentes",
     "Nombre": int(X_raw.isna().mean(axis=1).gt(0.50).sum()),
     "Interprétation": "Signal de qualité à examiner ; pas d'exclusion automatique à cette étape."},
    {"Point": "Écart de lignes versus les 6 522 protéines annoncées dans l'article",
     "Nombre": X_raw.shape[1] - 6522,
     "Interprétation": "Réconcilier les conventions de comptage ; ne pas supprimer 14 lignes pour forcer l'accord."},
]
issues = pd.DataFrame(issues)
display(issues)
save_table(issues, "points_a_verifier.csv")

# %% [markdown]
# ## 4. Description de la cohorte
#
# Les tableaux et figures suivants décrivent les patients. Ils ne testent pas
# encore de relations entre chaque protéine et la survie. L'âge et les catégories
# ELN serviront plus tard de référence clinique.

# %%
durations = clinical["OS [months]"]
events = clinical["Death Event"]
eln_order = ["Favorable", "Intermediate", "Adverse"]
eln_labels = {"Favorable": "Favorable", "Intermediate": "Intermédiaire", "Adverse": "Défavorable"}
eln_colors = {"Favorable": "#21856b", "Intermediate": "#c08624", "Adverse": "#b7474d"}

cohort_summary = pd.DataFrame([
    ["Patients", len(clinical)],
    ["Décès observés", int(events.sum())],
    ["Patients censurés", int((events == 0).sum())],
    ["Censure (%)", float((events == 0).mean() * 100)],
    ["Femmes", int(clinical["Sex"].eq("f").sum())],
    ["Âge médian (années)", float(clinical["Age at Diagnosis [Years]"].median())],
    ["Âge minimum (années)", float(clinical["Age at Diagnosis [Years]"].min())],
    ["Âge maximum (années)", float(clinical["Age at Diagnosis [Years]"].max())],
    ["Groupes protéiques non imputés", X_raw.shape[1]],
    ["Groupes protéiques imputés publiés", X_published.shape[1]],
], columns=["Indicateur", "Valeur"])
display(cohort_summary.round(2))
save_table(cohort_summary, "description_cohorte.csv")

numeric_description = clinical[["Age at Diagnosis [Years]", "Peripheral Blasts [%]",
                                "Bone marrow Blasts [%]"]].describe().T
display(numeric_description.round(2))
save_table(numeric_description, "description_variables_numeriques.csv", index=True)

categories = pd.concat([
    clinical[column].value_counts(dropna=False).rename_axis("Categorie").reset_index(name="Effectif")
    .assign(Variable=column)
    for column in ["Sex", "ELN2017", "Precursor", "NPM1", "FLT3", "FAB"]
], ignore_index=True)[["Variable", "Categorie", "Effectif"]]
display(categories)
save_table(categories, "description_variables_categorielles.csv")

fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
axes[0].hist(clinical["Age at Diagnosis [Years]"], bins=14, color="#356589", edgecolor="white")
axes[0].set(xlabel="Âge au diagnostic (années)", ylabel="Patients", title="Âge")
eln_counts = clinical["ELN2017"].value_counts().reindex(eln_order)
axes[1].bar([eln_labels[g] for g in eln_order], eln_counts, color=[eln_colors[g] for g in eln_order])
axes[1].set(ylabel="Patients", title="Risque ELN2017")
for i, n in enumerate(eln_counts):
    axes[1].text(i, n + 1, str(n), ha="center")
outcome_counts = [int(events.sum()), int((events == 0).sum())]
axes[2].bar(["Décès observés", "Censurés"], outcome_counts, color=["#b7474d", "#356589"])
axes[2].set(ylabel="Patients", title="Statut au dernier suivi")
for i, n in enumerate(outcome_counts):
    axes[2].text(i, n + 1, str(n), ha="center")
fig.suptitle(f"Cohorte de découverte : {len(clinical)} patients", fontsize=14)
fig.tight_layout()
show_figure(fig, "01_description_cohorte.png")

# %% [markdown]
# ## 5. Censure, survie globale et durée du suivi
#
# `Death Event = 1` : la durée observée va jusqu'au décès.
# `Death Event = 0` : la durée va jusqu'au dernier suivi ; la survie ultérieure est
# inconnue. Les patients censurés restent dans l'analyse.
#
# L'estimateur Kaplan-Meier tient compte de cette censure. La **médiane de survie**
# est le premier temps où la courbe atteint 50 %. Si cela n'arrive pas pendant
# l'observation, elle est déclarée **non atteinte**, sans extrapoler.
#
# Pour décrire la durée potentielle de suivi, on utilise le **Kaplan-Meier inversé**,
# avec les indicateurs de décès et de censure inversés. Les deux médianes ne
# répondent pas à la même question. Les intervalles des courbes sont à 95 %.

# %%
km_global = KaplanMeierFitter().fit(durations, event_observed=events, label="Tous les patients")
km_followup = KaplanMeierFitter().fit(durations, event_observed=1 - events, label="Suivi (KM inversé)")


def format_time(value):
    return f"{value:.1f} mois" if np.isfinite(value) else "Non atteinte pendant le suivi"


survival_summary = pd.DataFrame([
    ["Médiane de survie Kaplan-Meier", format_time(km_global.median_survival_time_)],
    ["Médiane de suivi Kaplan-Meier inversé", format_time(km_followup.median_survival_time_)],
    ["Durée observée minimum", format_time(durations.min())],
    ["Durée observée maximum", format_time(durations.max())],
], columns=["Indicateur", "Estimation"])
display(survival_summary)
save_table(survival_summary, "resume_survie_et_suivi.csv")

horizon_records = []
for month in [12, 24, 36, 60]:
    ci = km_global.confidence_interval_survival_function_.loc[
        km_global.confidence_interval_survival_function_.index <= month
    ].iloc[-1]
    horizon_records.append({
        "Mois": month, "Survie_KM": float(km_global.predict(month)),
        "IC95_inferieur": float(ci.iloc[0]), "IC95_superieur": float(ci.iloc[1]),
        "Patients_a_risque_avant_t": int((durations >= month).sum()),
        "Deces_avant_ou_a_t": int(((durations <= month) & events.eq(1)).sum()),
        "Censures_avant_ou_a_t": int(((durations <= month) & events.eq(0)).sum()),
    })
horizon_summary = pd.DataFrame(horizon_records)
display(horizon_summary.round(3))
save_table(horizon_summary, "survie_aux_horizons.csv")

# %%
# A dedicated table axis keeps the at-risk counts readable and in French.
time_ticks = np.arange(0, float(durations.max()) + 1, 12)
time_limit = float(np.ceil(durations.max() / 12) * 12)


def add_risk_table(axis, groups):
    axis.axis("off")
    counts = [[str(int((times >= t).sum())) for t in time_ticks] for _, times in groups]
    table = axis.table(
        cellText=counts, rowLabels=[label for label, _ in groups],
        colLabels=[f"{t:.0f}" for t in time_ticks], cellLoc="center", loc="center",
        bbox=[0.12, 0.04, 0.86, 0.70],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#dce2e8")
        if row == 0:
            cell.set_facecolor("#eaf0f5")
    axis.text(0, 0.94, "Patients à risque juste avant le temps indiqué (mois)",
              transform=axis.transAxes, fontsize=9)


fig = plt.figure(figsize=(10.5, 7))
grid = fig.add_gridspec(2, 1, height_ratios=[4.5, 1.05], hspace=0.30)
ax, table_ax = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])
km_global.plot_survival_function(ax=ax, color="#356589", ci_show=True,
                                 show_censors=True, censor_styles={"marker": "+", "ms": 5})
ax.axhline(0.5, color="#777777", linestyle="--", linewidth=0.8)
ax.set(xlim=(0, time_limit), ylim=(0, 1.03), xticks=time_ticks,
       xlabel="Temps depuis le diagnostic (mois)", ylabel="Probabilité de survie",
       title=f"Survie globale Kaplan-Meier (n={len(clinical)}, décès={int(events.sum())})")
ax.text(0.98, 0.95, f"Médiane : {format_time(km_global.median_survival_time_)}\n+ : observations censurées",
        transform=ax.transAxes, ha="right", va="top", fontsize=9)
add_risk_table(table_ax, [("Tous", durations)])
show_figure(fig, "02_km_global.png")

# %%
fig = plt.figure(figsize=(10.5, 8))
grid = fig.add_gridspec(2, 1, height_ratios=[4.5, 1.45], hspace=0.30)
ax, table_ax = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])
risk_groups, eln_records = [], []
for group in eln_order:
    subset = clinical.loc[clinical["ELN2017"].eq(group)]
    label = f"{eln_labels[group]} (n={len(subset)})"
    fitter = KaplanMeierFitter().fit(subset["OS [months]"], subset["Death Event"], label=label)
    fitter.plot_survival_function(ax=ax, color=eln_colors[group], ci_show=True, ci_alpha=0.10,
                                  show_censors=True, censor_styles={"marker": "+", "ms": 4})
    risk_groups.append((eln_labels[group], subset["OS [months]"]))
    eln_records.append({"ELN2017": group, "Patients": len(subset),
                        "Deces": int(subset["Death Event"].sum()),
                        "Censures": int(subset["Death Event"].eq(0).sum()),
                        "Mediane_survie": format_time(fitter.median_survival_time_),
                        "Survie_12_mois": float(fitter.predict(12)),
                        "Survie_24_mois": float(fitter.predict(24))})
ax.set(xlim=(0, time_limit), ylim=(0, 1.03), xticks=time_ticks,
       xlabel="Temps depuis le diagnostic (mois)", ylabel="Probabilité de survie",
       title="Survie selon ELN2017 : description non ajustée")
ax.legend(loc="upper right")
add_risk_table(table_ax, risk_groups)
show_figure(fig, "03_km_eln.png")
eln_survival = pd.DataFrame(eln_records)
display(eln_survival.round(3))
save_table(eln_survival, "survie_par_eln.csv")

# %% [markdown]
# **Lecture :** les différences visuelles entre groupes ELN sont descriptives et
# non ajustées. Elles ne mesurent pas encore la performance d'un modèle pour un
# nouveau patient. La fin des courbes repose sur peu de patients à risque.

# ## 6. Qualité du protéome avant imputation
#
# Le taux de valeurs manquantes est calculé sur le **non-imputé**. Les absences
# d'une mesure de spectrométrie peuvent dépendre de l'abondance et de la limite
# de détection ; leur remplacement n'est pas une opération neutre.
#
# Les protéines sans valeur observée sont identifiées. Elles ne sont pas utilisées
# pour la PCA. Les noms de gènes vides sont conservés avec leur accession.

# %%
missing_patient = X_raw.isna().mean(axis=1)
missing_protein = X_raw.isna().mean(axis=0)
protein_quality = annotations.copy()
protein_quality["n_observations"] = X_raw.notna().sum(axis=0)
protein_quality["pct_manquants"] = missing_protein * 100
protein_quality["variance_observee"] = X_raw.var(axis=0)
protein_quality["aucune_mesure_observee"] = X_raw.isna().all(axis=0)
protein_quality["symbole_gene_absent"] = annotations["PG.Genes"].eq("")
save_table(protein_quality, "qualite_par_groupe_proteique.csv", index=True)

patient_quality = acquisitions.copy()
patient_quality["n_groupes_observes"] = X_raw.notna().sum(axis=1)
patient_quality["pct_manquants"] = missing_patient * 100
patient_quality["mediane_intensite_log2"] = X_raw.median(axis=1)
save_table(patient_quality, "qualite_par_patient.csv", index=True)
flagged_patients = patient_quality.loc[patient_quality["pct_manquants"] > 50].sort_values(
    "pct_manquants", ascending=False
)
display(Markdown("**Patients à examiner : plus de 50 % de mesures manquantes.** "
                 "Ce seuil signale un point de qualité ; ces patients sont conservés."))
display(flagged_patients[["date_acquisition", "n_groupes_observes", "pct_manquants"]].round(2))
save_table(flagged_patients, "patients_a_examiner.csv", index=True)

quality_summary = pd.DataFrame([
    ["Groupes non imputés", X_raw.shape[1]],
    ["Groupes imputés publiés", X_published.shape[1]],
    ["Valeurs manquantes dans le non-imputé (%)", float(X_raw.isna().to_numpy().mean() * 100)],
    ["Absences minimum par patient (%)", float(missing_patient.min() * 100)],
    ["Absences médianes par patient (%)", float(missing_patient.median() * 100)],
    ["Absences maximum par patient (%)", float(missing_patient.max() * 100)],
    ["Patients à plus de 50 % de mesures absentes", int(missing_patient.gt(0.50).sum())],
    ["Groupes sans mesure observée", int(X_raw.isna().all(axis=0).sum())],
    ["Groupes à variance observée nulle", int(X_raw.var(axis=0).eq(0).sum())],
    ["Groupes sans symbole de gène", int(annotations["PG.Genes"].eq("").sum())],
    ["Groupes avec plusieurs symboles (séparateur ;)", int(annotations["PG.Genes"].str.contains(";", regex=False).sum())],
    ["Groupes à au moins 80 % de valeurs observées", int(missing_protein.le(0.20).sum())],
], columns=["Indicateur", "Valeur"])
display(quality_summary.round(3))
save_table(quality_summary, "resume_qualite_proteome.csv")

acquisition_counts = acquisitions.groupby(["date_acquisition", "instrument"], dropna=False).size().reset_index(name="Patients")
display(acquisition_counts)
save_table(acquisition_counts, "sessions_acquisition.csv")

# %%
fig, axes = plt.subplots(2, 2, figsize=(13, 9))
observed_values = X_raw.to_numpy().ravel()
observed_values = observed_values[np.isfinite(observed_values)]
axes[0, 0].hist(observed_values, bins=70, color="#356589", edgecolor="white")
axes[0, 0].set(xlabel="Intensité log2 publiée", ylabel="Mesures observées",
               title="Distribution avant imputation")
sorted_missing = (missing_patient.sort_values() * 100)
axes[0, 1].bar(np.arange(len(sorted_missing)), sorted_missing, color="#478d91", width=1)
axes[0, 1].axhline(sorted_missing.median(), color="#a8454a", linestyle="--",
                   label=f"Médiane : {sorted_missing.median():.1f} %")
axes[0, 1].set(xlabel="Patients triés par taux de valeurs manquantes",
               ylabel="Valeurs manquantes (%)", title="Absences par patient")
axes[0, 1].legend()
axes[1, 0].hist(missing_protein * 100, bins=np.linspace(0, 100, 26),
                color="#478d91", edgecolor="white")
axes[1, 0].axvline(20, color="#a8454a", linestyle="--", label="Seuil exploratoire de 20 %")
axes[1, 0].set(xlabel="Valeurs manquantes (%)", ylabel="Groupes de protéines",
               title="Absences par groupe protéique")
axes[1, 0].legend()
quantiles = X_raw.quantile([0.10, 0.25, 0.50, 0.75, 0.90], axis=1).T.sort_values(0.50)
positions = np.arange(len(quantiles))
axes[1, 1].fill_between(positions, quantiles[0.10], quantiles[0.90], color="#d8e4ee", label="10e-90e percentiles")
axes[1, 1].fill_between(positions, quantiles[0.25], quantiles[0.75], color="#92b5d0", label="25e-75e percentiles")
axes[1, 1].plot(positions, quantiles[0.50], color="#356589", label="Médiane")
axes[1, 1].set(xlabel="Patients triés par intensité médiane", ylabel="Intensité log2",
               title="Distribution des mesures par patient")
axes[1, 1].legend(fontsize=8)
fig.suptitle("Qualité du protéome non imputé", fontsize=14)
fig.tight_layout()
show_figure(fig, "04_qualite_proteome.png")

# %% [markdown]
# ## 7. Comparaison avec le fichier imputé publié
#
# Le fichier imputé est une version filtrée du protéome. On compare les groupes
# par **accession complète**, jamais par position de ligne. Les auteurs décrivent
# un filtrage à 80 % de valeurs valides et une imputation Perseus de faibles
# abondances. Nous ne supposons pas que leur prétraitement est neutre pour une
# validation prospective.

# %%
common_groups = X_published.columns.intersection(X_raw.columns)
imputed_only = X_published.columns.difference(X_raw.columns)
raw_only = X_raw.columns.difference(X_published.columns)
matching_raw = X_raw.loc[:, common_groups]
matching_imputed = X_published.loc[:, common_groups]
observed_mask = matching_raw.notna().to_numpy()
differences = np.abs(matching_raw.to_numpy() - matching_imputed.to_numpy())[observed_mask]
agreement = pd.DataFrame([
    ["Groupes partagés par accession", len(common_groups)],
    ["Groupes uniquement dans le non-imputé", len(raw_only)],
    ["Groupes uniquement dans l'imputé", len(imputed_only)],
    ["Cellules manquantes d'origine dans les groupes partagés", int(matching_raw.isna().sum().sum())],
    ["Mesures observées comparées", len(differences)],
    ["Mesures observées modifiées au-delà de 1e-8", int((differences > 1e-8).sum())],
    ["Écart absolu maximum sur les observations", float(differences.max()) if len(differences) else np.nan],
    ["Groupes imputés publiés à plus de 20 % d'absences d'origine",
     int(missing_protein.reindex(X_published.columns).gt(0.20).sum())],
    ["Absences maximum parmi les groupes imputés publiés (%)",
     float(missing_protein.reindex(X_published.columns).max() * 100)],
], columns=["Vérification", "Valeur"])
display(agreement)
save_table(agreement, "comparaison_non_impute_impute.csv")
display(Markdown("Le filtre global à 80 % de valeurs observées ne reproduit pas exactement "
                 "la liste du fichier imputé publié. Cet écart est documenté ; il ne faut pas "
                 "supposer les deux prétraitements identiques."))

# %% [markdown]
# ## 8. PCA exploratoire avec prétraitement explicite
#
# Cette PCA sert à visualiser la structure des données. Elle utilise le non-imputé,
# retient les groupes avec au moins 80 % de valeurs observées et une variance
# non nulle, puis remplace les absences par la **médiane de chaque groupe** et
# standardise chaque variable. Cette convention exploratoire ne reproduit pas la
# PCA probabiliste du papier et ne résout pas le mécanisme d'absence MNAR.
#
# Les paramètres sont ici calculés sur toute la cohorte pour la description.
# Cette transformation ne pourra pas être réutilisée telle quelle pour annoncer
# une performance prédictive : il faudra l'ajuster dans chaque partition d'apprentissage.
# Les couleurs par date d'acquisition aident à examiner un éventuel effet technique.

# %%
eligible = missing_protein.le(0.20) & X_raw.var(axis=0).gt(0)
X_exploration = X_raw.loc[:, eligible]
assert X_exploration.shape[1] > 1 and not X_exploration.isna().all(axis=0).any()
median_imputer = SimpleImputer(strategy="median")
standardizer = StandardScaler()
X_filled = median_imputer.fit_transform(X_exploration)
X_scaled = standardizer.fit_transform(X_filled)
assert np.isfinite(X_scaled).all()
pca = PCA(n_components=min(10, len(clinical) - 1, X_scaled.shape[1]),
          svd_solver="randomized", random_state=RANDOM_STATE)
coordinates = pca.fit_transform(X_scaled)
pca_scores = pd.DataFrame(coordinates, index=clinical.index,
                          columns=[f"PC{i + 1}" for i in range(coordinates.shape[1])])
pca_scores = pca_scores.join(clinical[["ELN2017", "Age at Diagnosis [Years]"]]).join(
    patient_quality[["date_acquisition", "instrument", "pct_manquants"]]
)
save_table(pca_scores, "coordonnees_pca.csv", index=True)
variance_explained = pd.DataFrame({
    "Composante": [f"PC{i + 1}" for i in range(pca.n_components_)],
    "Variance_expliquee_pct": pca.explained_variance_ratio_ * 100,
    "Variance_cumulee_pct": np.cumsum(pca.explained_variance_ratio_) * 100,
})
display(Markdown(f"PCA : **{len(clinical)} patients x {X_exploration.shape[1]} groupes protéiques**."))
display(variance_explained.round(2))
save_table(variance_explained, "variance_expliquee_pca.csv")

# %%
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
for group in eln_order:
    mask = pca_scores["ELN2017"].eq(group)
    axes[0].scatter(pca_scores.loc[mask, "PC1"], pca_scores.loc[mask, "PC2"],
                    label=eln_labels[group], color=eln_colors[group], alpha=0.8,
                    s=35, edgecolors="white", linewidths=0.4)
axes[0].legend(title="ELN2017", fontsize=9)
dates = pca_scores["date_acquisition"].fillna("Non extraite")
date_palette = plt.get_cmap("tab10")
for i, date in enumerate(sorted(dates.unique())):
    mask = dates.eq(date)
    label = f"{date[6:8]}/{date[4:6]}/{date[:4]}" if len(date) == 8 and date.isdigit() else date
    axes[1].scatter(pca_scores.loc[mask, "PC1"], pca_scores.loc[mask, "PC2"],
                    label=label, color=date_palette(i % 10), alpha=0.8,
                    s=35, edgecolors="white", linewidths=0.4)
axes[1].legend(title="Date d'acquisition", fontsize=8, loc="best")
for ax in axes:
    ax.set(xlabel=f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f} %)",
           ylabel=f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f} %)")
axes[0].set_title("Structure et risque clinique")
axes[1].set_title("Structure et sessions techniques")
fig.suptitle("PCA exploratoire : protéome non imputé filtré", fontsize=14)
fig.tight_layout()
show_figure(fig, "05_pca_exploratoire.png")

fig, ax = plt.subplots(figsize=(9, 4.5))
positions = np.arange(1, pca.n_components_ + 1)
ax.bar(positions, pca.explained_variance_ratio_ * 100, color="#356589", label="Par composante")
ax.plot(positions, np.cumsum(pca.explained_variance_ratio_) * 100, marker="o",
        color="#c08624", label="Cumul")
ax.set(xlabel="Composante principale", ylabel="Variance expliquée (%)", xticks=positions,
       title="Variance expliquée par les dix premières composantes")
ax.legend()
fig.tight_layout()
show_figure(fig, "06_variance_pca.png")

# %% [markdown]
# Une séparation visuelle selon les sessions peut refléter un effet technique,
# une différence de recrutement ou un mélange des deux. Elle n'établit pas à elle
# seule un effet de lot à supprimer. Une PCA ne prouve pas l'existence de sous-types
# biologiques et ne sélectionne pas les protéines pronostiques.
#
# ## 9. Synthèse pour le rendez-vous et reproductibilité
#
# Cette synthèse reprend les chiffres réellement calculés. Elle distingue les
# vérifications réussies des points qui demandent une interprétation scientifique.

# %%
global_missing_pct = float(X_raw.isna().to_numpy().mean() * 100)
followup_median = format_time(km_followup.median_survival_time_)
survival_median = format_time(km_global.median_survival_time_)
lines = [
    "# Première prise en main : cohorte de découverte", "",
    "## Cohorte et survie", "",
    f"- {len(clinical)} patients, {int(events.sum())} décès observés et {int(events.eq(0).sum())} observations censurées.",
    f"- Âge médian : {clinical['Age at Diagnosis [Years]'].median():.1f} ans.",
    f"- Médiane de survie Kaplan-Meier : {survival_median}.",
    f"- Médiane de suivi Kaplan-Meier inversé : {followup_median}.",
]
for _, row in horizon_summary.iterrows():
    lines.append(f"- Survie à {int(row['Mois'])} mois : {row['Survie_KM'] * 100:.1f} % "
                 f"(IC 95 % : {row['IC95_inferieur'] * 100:.1f}-{row['IC95_superieur'] * 100:.1f} %), "
                 f"{int(row['Patients_a_risque_avant_t'])} patients à risque juste avant ce temps.")
lines += [
    "", "## Protéome et qualité", "",
    f"- Non imputé : {X_raw.shape[1]} groupes protéiques x {len(X_raw)} patients.",
    f"- Imputé publié : {X_published.shape[1]} groupes protéiques x {len(X_published)} patients.",
    f"- Valeurs manquantes avant imputation : {global_missing_pct:.2f} %.",
    f"- Groupes sans mesure observée : {int(X_raw.isna().all(axis=0).sum())}.",
    f"- Groupes sans symbole de gène : {int(annotations['PG.Genes'].eq('').sum())}.",
    f"- Patients à plus de 50 % de mesures manquantes : {', '.join(flagged_patients.index)}. "
    "Ils sont signalés, sans exclusion automatique.",
    f"- {int(missing_protein.reindex(X_published.columns).gt(0.20).sum())} groupes du fichier imputé "
    "ont plus de 20 % d'absences dans le non-imputé : le filtrage publié doit être clarifié.",
    f"- PCA descriptive : {X_exploration.shape[1]} groupes, imputation médiane et standardisation explicites.",
    f"- Variance expliquée : PC1 = {pca.explained_variance_ratio_[0] * 100:.2f} %, "
    f"PC2 = {pca.explained_variance_ratio_[1] * 100:.2f} %.",
    "- Appariement par identifiant vérifié ; F103 conservé ; annotations exclues des colonnes de patients.",
    "", "## Points à discuter", "",
    "- Définition de FLT3ITD VAF versus ratio allélique : plusieurs valeurs dépassent 1.",
    "- Réconciliation entre les lignes du classeur et les 6 522 protéines annoncées dans le papier.",
    "- Absences conditionnelles de RFS et FLT3-ITD ; pas d'imputation automatique des données cliniques.",
    "- Interprétation des sessions d'acquisition dans la structure exploratoire.",
    "- Qualité des trois patients très incomplets et politique de sensibilité avant modélisation.",
    "- Choix des horizons et du protocole de comparaison âge + ELN / protéines / modèle combiné.",
    "", "## Limites et prochaine étape", "",
    "Les courbes par ELN sont descriptives et non ajustées. La PCA n'est pas une preuve de sous-types ni de valeur pronostique. "
    "Aucune performance prédictive n'est estimée. La cohorte de validation n'est pas analysée.",
    "", "La prochaine étape sera l'analyse des associations pronostiques avec correction des tests multiples, "
    "après examen de ces contrôles et validation du protocole.",
    "", "## Sources et méthodes", "",
    "- Data S1 Discovery Cohort.xlsx : Clinical Characteristics, Unimputed Proteome, Imputed Proteome.",
    "- Jayavelu et al., Cancer Cell (2022), DOI : https://doi.org/10.1016/j.ccell.2022.02.006.",
    "- Survie et intervalles : https://lifelines.readthedocs.io/en/stable/fitters/univariate/KaplanMeierFitter.html.",
    "- Prévention des fuites lors de la future modélisation : https://scikit-learn.org/stable/common_pitfalls.html.",
]
summary = "\n".join(lines) + "\n"
(OUT / "SYNTHESE.md").write_text(summary, encoding="utf-8")
display(Markdown(summary))

assert sha256(SOURCE) == source_hash, "Le fichier source a changé pendant l'analyse."
manifest = {
    "source": SOURCE.name, "source_sha256": source_hash,
    "sheets_used": ["Cover Sheet", "Clinical Characteristics", "Unimputed Proteome", "Imputed Proteome"],
    "python": platform.python_version(), "packages": versions,
    "n_patients": len(clinical), "n_events": int(events.sum()),
    "n_protein_groups_raw": X_raw.shape[1], "n_protein_groups_published_imputed": X_published.shape[1],
    "pca": {"missing_threshold": 0.20, "filter": "Observed variance > 0",
            "imputation": "Per-protein median", "scaling": "Per-protein standardization",
            "random_state": RANDOM_STATE, "n_groups": X_exploration.shape[1]},
    "validation_cohort_used": False,
    "limitations": ["Descriptive analysis only", "No causal or predictive claims"],
    "analysis_source_sha256": sha256(ROOT / "01_prise_en_main.py"),
    "loader_source_sha256": sha256(ROOT / "src" / "aml_data.py"),
}
(OUT / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
print("Contrôles terminés. Source inchangée. Tableaux, figures et synthèse enregistrés.")

# %% [markdown]
# ## Utilisation
#
# Sélectionner l'interpréteur du dossier `.venv`, puis exécuter les cellules dans
# l'ordre. Le notebook livré contient déjà les résultats. Pour reconstruire et
# exécuter depuis le terminal :
#
# ```powershell
# & '.venv/Scripts/python.exe' 'scripts/execute_notebook.py'
# ```
#
# Le fichier `01_prise_en_main.py` contient les mêmes cellules au format texte.
# Si une cellule est modifiée dans le notebook, éviter de reconstruire depuis ce
# fichier avant d'y reporter la modification. Les fichiers du dossier `outputs`
# sont régénérés à chaque exécution ; les classeurs sources ne sont jamais écrits.
