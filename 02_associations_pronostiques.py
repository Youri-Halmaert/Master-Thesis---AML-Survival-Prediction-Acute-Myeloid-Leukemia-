# %% [markdown]
# # Associations pronostiques des protéines dans la LAM
#
# **Objectif :** rechercher des associations avec la survie globale, avant toute
# construction d'un modèle prédictif. L'analyse principale exclut provisoirement
# F11, F86 et F132 pour leur forte proportion de mesures protéiques manquantes.
# Les données sources et le notebook descriptif à 177 patients restent conservés.
# La cohorte de validation ne participe pas à cette analyse.
#
# Pour chaque groupe protéique : Cox univarié, puis Cox ajusté sur l'âge et ELN.
# Les familles de tests sont corrigées par Benjamini-Hochberg à FDR 5 %.
# Des analyses de voies et des scores mitochondriaux complètent cette exploration.

# %%
from pathlib import Path
import importlib.metadata
import json
import sys

from IPython.display import Image, Markdown, display
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path.cwd()
if not (ROOT / "Data S1 Discovery Cohort.xlsx").exists():
    ROOT = next(parent for parent in ROOT.parents if (parent / "Data S1 Discovery Cohort.xlsx").exists())
sys.path.insert(0, str(ROOT))
from src.aml_associations import CONFIG, EXCLUDED_PATIENTS, run_analysis

OUT = ROOT / "outputs" / "02_associations_pronostiques"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 180, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.2, "axes.titleweight": "bold"})


def read_table(name):
    return pd.read_csv(OUT / name, keep_default_na=True)


def show_figure(fig, name):
    fig.savefig(FIG / name, bbox_inches="tight", facecolor="white")
    display(Image(filename=str(FIG / name)))
    plt.close(fig)


def short_label(row):
    gene = row.get("PG.Genes", "")
    gene = str(gene) if pd.notna(gene) and str(gene) else str(row["protein_group"])
    return gene[:28]


display(pd.Series(CONFIG, name="Choix fixés avant les tests").to_frame())

# %% [markdown]
# ## 1. Protocole statistique
#
# - Exclusions de qualité fixées : F11, F86 et F132. La cible est le couple durée
#   depuis le diagnostic / décès observé. Les observations censurées sont conservées.
# - Filtrage des protéines sur les 174 patients : au moins 80 % de valeurs observées,
#   variance positive et au moins 20 décès parmi les observations disponibles.
# - Analyse principale sur les **mesures observées, sans imputation**. L'effectif
#   varie donc selon la protéine et est rapporté pour chaque Cox. Ce choix évite
#   de traiter des abondances imputées comme des observations certaines ; il ne
#   corrige pas un mécanisme d'absence dépendant de l'abondance (MNAR).
# - Protéine en continu, standardisée sur les observations disponibles : HR par
#   augmentation d'un écart-type. Âge linéaire par 10 ans ; ELN catégoriel, référence
#   favorable. Aucun champ obtenu après traitement n'entre dans l'ajustement.
# - Cox non pénalisé, gestion Efron des temps de décès identiques. Les échecs et
#   avertissements numériques sont enregistrés. Pour la correction multiple,
#   leurs tests sont conservés dans la famille avec p = 1, sans déclaration positive.
# - BH sur tous les groupes éligibles, séparément pour l'univarié et l'ajusté.
#   **La famille ajustée constitue le résultat principal.** Les deux analyses sur
#   les mêmes données ne sont pas deux validations indépendantes.
#
# Le modèle ajusté est :
#
# $$h(t)=h_0(t)\exp(\beta_P P_z + \beta_A\,\text{âge}/10
#   +\beta_I I_{ELN\ intermédiaire}+\beta_D I_{ELN\ défavorable}).$$
#
# HR > 1 signifie un taux instantané de décès plus élevé associé à l'abondance,
# à covariables fixées. Cela ne démontre ni causalité ni durée de survie individuelle.

# %%
# The calculation is reused only if data, protocol, code and references have identical hashes.
manifest = run_analysis(ROOT)
results = read_table("cox_toutes_proteines.csv")
genes = read_table("genes_representants.csv")
pathways = read_table("enrichissements_voies.csv")
mito = read_table("cox_scores_mitochondriaux.csv")
diagnostics = read_table("diagnostics_risques_proportionnels.csv")
sensitivity = read_table("sensibilites_candidats.csv")

assert manifest["n_patients"] == 174 and manifest["n_events"] == 66
assert manifest["validation_cohort_used"] is False
assert results["protein_group"].is_unique
assert results["n"].le(174).all()
assert results[["univariate_q", "adjusted_q"]].apply(lambda col: col.between(0, 1).all()).all()
assert not results.loc[results["adjusted_status"].ne("ok"), "adjusted_significant"].any()

overview = pd.DataFrame([
    ["Patients", manifest["n_patients"]], ["Décès observés", manifest["n_events"]],
    ["Groupes protéiques testés", len(results)],
    ["Effectif minimum par protéine", int(results["n"].min())],
    ["Effectif maximum par protéine", int(results["n"].max())],
    ["Associations univariées à FDR < 5 %", manifest["univariate_significant"]],
    ["Associations ajustées à FDR < 5 %", manifest["adjusted_significant"]],
    ["Ajustements univariés non valides", manifest["univariate_nonvalid"]],
    ["Ajustements âge + ELN non valides", manifest["adjusted_nonvalid"]],
], columns=["Indicateur", "Valeur"])
display(overview)
overview.to_csv(OUT / "resume_associations.csv", index=False, encoding="utf-8-sig")
display(read_table("cox_reference_clinique.csv").round(4))

# %% [markdown]
# ## 2. Associations par groupe protéique
#
# Les tables complètes contiennent accessions, annotations, effectifs, événements,
# écart-type observé, coefficients, HR, intervalles à 95 %, p, q et état numérique.
# Les intervalles de Wald sont **ponctuels**, sans correction de couverture simultanée.
# Une petite p-value avant correction ne suffit pas à retenir une association.

# %%
significant = results.loc[results["adjusted_significant"]].copy()
display_columns = ["protein_group", "PG.Genes", "n", "events", "adjusted_HR",
                   "adjusted_HR_low", "adjusted_HR_high", "adjusted_p", "adjusted_q",
                   "ph_checked", "ph_p"]
display(Markdown(f"**{len(significant)} groupes associés à la survie après ajustement et correction BH.**"))
display((significant if len(significant) else results).head(20)[display_columns].round(5))
if not len(significant):
    display(Markdown("La table ci-dessus présente seulement les associations les mieux classées ; "
                     "aucune n'est déclarée significative après correction. Le seuil n'est pas relâché."))

nonvalid = results.loc[results["adjusted_status"].ne("ok") | results["univariate_status"].ne("ok")]
display(Markdown(f"Ajustements à examiner : **{len(nonvalid)} groupes**. Les messages sont conservés dans le CSV complet."))
if len(nonvalid):
    display(nonvalid[["protein_group", "univariate_status", "adjusted_status",
                      "univariate_warning", "adjusted_warning", "adjusted_error"]].head(8))

# %%
valid = results.loc[results["adjusted_status"].eq("ok")].copy()
mito_groups = set(genes.loc[genes["mitocarta3"], "protein_group"])
valid["mitochondrial"] = valid["protein_group"].isin(mito_groups)
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
for mask, color, label in [
    (~valid["adjusted_significant"], "#b7c3cd", "FDR ≥ 5 %"),
    (valid["adjusted_significant"] & valid["adjusted_coef"].lt(0), "#21856b", "HR < 1, FDR < 5 %"),
    (valid["adjusted_significant"] & valid["adjusted_coef"].gt(0), "#b7474d", "HR > 1, FDR < 5 %"),
]:
    subset = valid.loc[mask]
    axes[0].scatter(subset["adjusted_coef"] / np.log(2), -np.log10(subset["adjusted_q"].clip(lower=1e-300)),
                    s=14, alpha=0.55, color=color, label=label)
axes[0].axhline(-np.log10(0.05), color="#555555", linestyle="--", linewidth=1)
axes[0].axvline(0, color="#777777", linewidth=0.8)
axes[0].set(xlabel="log₂(HR ajusté par écart-type)", ylabel="−log₁₀(q BH)", title="Associations ajustées")
axes[0].legend(fontsize=8)
paired = valid.loc[valid["univariate_status"].eq("ok")]
for membership, color, label in [(False, "#a8b8c6", "Autres groupes"), (True, "#bc762e", "Représentants MitoCarta3")]:
    subset = paired.loc[paired["mitochondrial"].eq(membership)]
    axes[1].scatter(subset["univariate_coef"], subset["adjusted_coef"], s=14, alpha=0.6, color=color, label=label)
limits = [float(min(paired["univariate_coef"].min(), paired["adjusted_coef"].min())),
          float(max(paired["univariate_coef"].max(), paired["adjusted_coef"].max()))]
axes[1].plot(limits, limits, color="#555555", linestyle="--", linewidth=1)
axes[1].set(xlabel="Coefficient univarié (log HR)", ylabel="Coefficient ajusté (log HR)",
            title="Effet de l'ajustement âge + ELN")
axes[1].legend(fontsize=8)
fig.tight_layout()
show_figure(fig, "01_associations_et_ajustement.png")

# %%
forest = valid.head(15).iloc[::-1].copy()
fig, ax = plt.subplots(figsize=(10, 7))
positions = np.arange(len(forest))
colors = ["#b7474d" if value else "#8297a8" for value in forest["adjusted_significant"]]
for i, (_, row) in enumerate(forest.iterrows()):
    ax.errorbar(row["adjusted_HR"], i,
                xerr=[[row["adjusted_HR"] - row["adjusted_HR_low"]], [row["adjusted_HR_high"] - row["adjusted_HR"]]],
                fmt="o", color=colors[i], capsize=3)
labels = [f"{short_label(row)}  (n={int(row['n'])}, q={row['adjusted_q']:.3g})" for _, row in forest.iterrows()]
ax.set_yticks(positions, labels)
ax.set_xscale("log")
ax.axvline(1, color="#555555", linestyle="--")
ax.set(xlabel="HR ajusté par écart-type, IC ponctuel à 95 %",
       title="Quinze associations ajustées les mieux classées")
fig.tight_layout()
show_figure(fig, "02_hr_candidats.png")

# %% [markdown]
# ## 3. Hypothèse de risques proportionnels et sensibilités
#
# Le test de Schoenfeld avec transformation de rang est réalisé sur la référence
# clinique et les trente associations ajustées les mieux classées. Le diagnostic
# est corrigé sur toutes les covariables de ces trente modèles ; son absence de
# significativité ne prouve pas les risques proportionnels. Il s'agit d'un contrôle
# exploratoire après sélection. Les autres protéines ne sont pas déclarées vérifiées.
#
# Trois sensibilités ciblées sont calculées pour ces candidats : fichier imputé
# publié sur 174 patients, réintégration des trois patients avec mesures observées,
# et stratification de la fonction de risque de base par date d'acquisition.
# Ces sensibilités ne sont pas des validations indépendantes, et leurs p-values
# nominales ne remplacent pas la correction multiple principale.

# %%
display(read_table("diagnostic_ph_reference.csv").round(4))
protein_ph = diagnostics.loc[diagnostics["variable"].eq("protein_z")]
display(protein_ph.sort_values("ph_p").head(15).round(4))
display(sensitivity[["protein_group", "scenario", "n", "events", "adjusted_status",
                     "adjusted_HR", "adjusted_p", "primary_q", "same_sign"]].head(24).round(4))
sign_consistency = sensitivity.groupby("scenario").apply(
    lambda frame: pd.Series({"n_testes": len(frame), "n_valides": int(frame["adjusted_status"].eq("ok").sum()),
                             "n_signes_concordants_valides": int((frame["same_sign"] & frame["adjusted_status"].eq("ok")).sum())}),
    include_groups=False,
)
display(sign_consistency)

# %% [markdown]
# ## 4. Voies biologiques : Reactome et MitoCarta
#
# On utilise les références officielles téléchargées et conservées localement,
# avec leurs empreintes dans le manifeste. MitoCarta3 contient 1 136 gènes humains ;
# les 149 MitoPathways décrivent une partie de cet inventaire.
#
# Pour passer des groupes protéiques aux gènes : seules les annotations à un seul
# symbole sont utilisées. Si plusieurs groupes portent le même symbole, le
# représentant est choisi par meilleure couverture puis accession alphabétique,
# **sans regarder la survie**. Les annotations ambiguës ne sont pas éclatées en
# plusieurs découvertes indépendantes.
#
# L'enrichissement hypergéométrique utilise comme univers les gènes représentés
# parmi les groupes testés, plutôt que tout le génome. Trois listes issues de la
# FDR ajustée sont étudiées : toutes les associations, HR > 1 et HR < 1. Les voies
# ayant 10 à 500 gènes mesurés sont testées. BH couvre les deux références et les
# trois directions ensemble ; une voie retenue doit aussi partager au moins trois
# gènes avec la liste. Les voies sont redondantes et les protéines corrélées : cette
# analyse sert à organiser des hypothèses, pas à démontrer un mécanisme causal.

# %%
pathway_hits = pathways.loc[pathways["significant"]]
display(Markdown(f"Univers : **{len(genes)} gènes représentants**. "
                 f"**{len(pathways)} tests d'enrichissement**, dont **{len(pathway_hits)} à FDR < 5 %** "
                 "avec au moins trois gènes partagés."))
display((pathway_hits if len(pathway_hits) else pathways).head(20)[
    ["collection", "pathway", "direction", "measured_genes_n", "overlap_n", "fold_enrichment", "q", "overlap_genes"]
])
if not len(pathway_hits):
    display(Markdown("Aucune voie ne remplit le critère corrigé. Les voies affichées restent exploratoires."))

plot_pathways = pathways.loc[pathways["direction"].ne("all") & pathways["overlap_n"].ge(3)].head(15).iloc[::-1]
fig, ax = plt.subplots(figsize=(12, max(4, 0.40 * len(plot_pathways) + 1.8)))
if len(plot_pathways):
    for i, (_, row) in enumerate(plot_pathways.iterrows()):
        ax.scatter(-np.log10(max(row["q"], 1e-300)), i, s=30 + 7 * row["overlap_n"],
                   color="#b7474d" if row["direction"] == "higher_hazard" else "#21856b", alpha=0.8)
    labels = [f"{row['pathway'][:62]} ({'HR > 1' if row['direction'] == 'higher_hazard' else 'HR < 1'})"
              for _, row in plot_pathways.iterrows()]
    ax.set_yticks(np.arange(len(plot_pathways)), labels)
    ax.axvline(-np.log10(0.05), color="#555555", linestyle="--")
else:
    ax.text(0.5, 0.5, "Pas de voie avec au moins trois gènes partagés", transform=ax.transAxes, ha="center")
ax.set(xlabel="−log₁₀(q BH sur les tests d'enrichissement)", title="Voies biologiques : résultats exploratoires")
fig.tight_layout()
show_figure(fig, "03_enrichissement_voies.png")

# %% [markdown]
# **Pistes biologiques, à distinguer des enrichissements significatifs :**
# Reactome regroupe LSS, PTDSS2 et VAPA dans le métabolisme des lipides. Le test
# d'enrichissement correspondant ne franchit pas la correction multiple ; ce
# rapprochement est une hypothèse fonctionnelle à approfondir.
# TBRG4 appartient à l'inventaire mitochondrial. Selon
# [UniProt Q969Z0](https://www.uniprot.org/uniprotkb/Q969Z0/entry), cette protéine,
# également nommée FASTKD4, intervient dans la maturation et la stabilité d'ARN
# mitochondriaux. Son association individuelle ne démontre pas l'enrichissement
# d'une voie mitochondriale entière.

# %% [markdown]
# ## 5. Scores mitochondriaux continus
#
# Complément indépendant du seuil de significativité des protéines : les ensembles
# mitochondriaux sont définis par la référence biologique avant consultation des
# résultats. Chaque score est la moyenne des abondances standardisées des gènes
# représentants de la voie, sur les mesures observées. On exige au moins dix gènes
# mesurés et 80 % de couverture de la voie chez un patient pour calculer son score.
# Les scores sont testés par Cox ajusté âge + ELN, avec leur propre famille BH.
#
# Ces moyennes ne reproduisent ni la classification Mito-AML ni le score du papier.
# Le score global MitoCarta3 et les voies imbriquées sont corrélés ; leur répétition
# ne constitue pas plusieurs confirmations indépendantes du même mécanisme.

# %%
display(mito[["pathway", "measured_genes_n", "n", "events", "adjusted_HR",
              "adjusted_HR_low", "adjusted_HR_high", "adjusted_p", "adjusted_q", "adjusted_status"]].head(20).round(5))
global_mito = mito.loc[mito["pathway"].eq("MitoCarta3_all")]
display(Markdown("**Score global de l'inventaire mitochondrial :**"))
display(global_mito[["pathway", "measured_genes_n", "n", "events", "adjusted_HR", "adjusted_p", "adjusted_q"]].round(5))

mito_plot = mito.loc[mito["adjusted_status"].eq("ok")].head(12)
if not mito_plot["pathway"].eq("MitoCarta3_all").any():
    mito_plot = pd.concat([mito_plot, global_mito.loc[global_mito["adjusted_status"].eq("ok")]])
mito_plot = mito_plot.iloc[::-1]
fig, ax = plt.subplots(figsize=(11, max(5, len(mito_plot) * 0.42 + 1.8)))
for i, (_, row) in enumerate(mito_plot.iterrows()):
    ax.errorbar(row["adjusted_HR"], i,
                xerr=[[row["adjusted_HR"] - row["adjusted_HR_low"]], [row["adjusted_HR_high"] - row["adjusted_HR"]]],
                fmt="o", capsize=3, color="#b7474d" if row["adjusted_significant"] else "#8297a8")
ax.set_yticks(np.arange(len(mito_plot)), [f"{r['pathway']} (q={r['adjusted_q']:.3g})" for _, r in mito_plot.iterrows()])
ax.axvline(1, color="#555555", linestyle="--")
ax.set_xscale("log")
ax.set(xlabel="HR ajusté par écart-type du score, IC ponctuel à 95 %", title="Scores de voies mitochondriales")
fig.tight_layout()
show_figure(fig, "04_scores_mitochondriaux.png")

# %% [markdown]
# ## 6. Synthèse et suite du projet
#
# Ces résultats sont calculés sur la cohorte de développement et ne mesurent pas
# la qualité d'une prédiction sur un nouveau patient. La future sélection de
# variables devra être refaite dans les partitions d'apprentissage. Les données
# manquantes, l'âge linéaire, les risques proportionnels et la date d'acquisition
# constituent des limites à discuter avant de définir une signature.

# %%
lines = [
    "# Associations pronostiques : première exploration", "",
    "## Protocole", "",
    f"- {manifest['n_patients']} patients et {manifest['n_events']} décès observés ; exclusions provisoires : {', '.join(EXCLUDED_PATIENTS)}.",
    f"- {len(results)} groupes testés, sur mesures observées après filtrage de qualité ; pas d'imputation dans l'analyse principale.",
    f"- Effectifs par protéine : {int(results['n'].min())} à {int(results['n'].max())} patients.",
    "- Cox univarié et Cox ajusté sur âge (par 10 ans) et ELN (référence favorable), non pénalisés.",
    "- HR protéique par écart-type observé ; correction BH séparée sur chaque famille complète.",
    "", "## Résultats protéiques", "",
    f"- Associations univariées à FDR < 5 % : {manifest['univariate_significant']}.",
    f"- Associations ajustées à FDR < 5 % : {manifest['adjusted_significant']}.",
    f"- Ajustements non valides : {manifest['univariate_nonvalid']} univariés et {manifest['adjusted_nonvalid']} ajustés ; messages conservés.",
]
for _, row in significant.head(10).iterrows():
    lines.append(f"- {short_label(row)} [{row['protein_group']}] : HR = {row['adjusted_HR']:.2f}, "
                 f"IC 95 % = {row['adjusted_HR_low']:.2f}-{row['adjusted_HR_high']:.2f}, "
                 f"q = {row['adjusted_q']:.3g}, n = {int(row['n'])}.")
if not len(significant):
    lines.append("- Aucune protéine n'atteint la FDR fixée ; les candidats les mieux classés ne sont pas des découvertes confirmées.")
lines += ["", "## Voies biologiques", "",
          f"- Univers d'enrichissement : {len(genes)} gènes représentants non ambigus, choisis sans utiliser la survie.",
          f"- {len(pathways)} tests Reactome/MitoCarta/MitoPathways ; {len(pathway_hits)} résultats à q < 0,05 et au moins trois gènes partagés.",
          f"- {len(mito)} scores mitochondriaux ajustés ; {int(mito['adjusted_significant'].sum())} à FDR < 5 %."]
lines += ["- Piste fonctionnelle : LSS, PTDSS2 et VAPA sont annotés au métabolisme des lipides dans Reactome, "
          "sans enrichissement significatif après correction.",
          "- TBRG4/FASTKD4 appartient à MitoCarta et intervient dans le métabolisme des ARN mitochondriaux "
          "(UniProt Q969Z0). Cela ne démontre pas une voie entière enrichie."]
if len(global_mito):
    row = global_mito.iloc[0]
    lines.append(f"- Score global MitoCarta3 : {int(row['measured_genes_n'])} gènes mesurés, "
                 f"HR = {row['adjusted_HR']:.2f}, q = {row['adjusted_q']:.3g}, n = {int(row['n'])}.")
for _, row in pathway_hits.head(6).iterrows():
    lines.append(f"- {row['pathway']} ({row['direction']}) : q = {row['q']:.3g}, {int(row['overlap_n'])} gènes partagés.")
ph_flags = int(protein_ph['ph_q_diagnostic_family'].lt(0.05).sum())
lines += ["", "## Diagnostics et limites", "",
          f"- Risques proportionnels examinés sur {len(protein_ph)} candidats ; {ph_flags} diagnostics protéiques à q < 0,05.",
          "- Les autres protéines ne sont pas déclarées conformes à l'hypothèse des risques proportionnels.",
          "- Sensibilités ciblées : fichier imputé publié, retour aux 177 patients, stratification par date d'acquisition.",
          "- Les diagnostics après sélection et les sensibilités ne constituent pas une validation indépendante.",
          "- Une association avec un taux instantané de décès plus élevé ou plus faible ne démontre pas une causalité.",
          "- Les voies se recouvrent et les protéines sont corrélées ; enrichissements et scores servent à structurer des hypothèses.",
          "- Les absences MNAR et les différences d'effectif entre protéines peuvent biaiser ou compliquer les associations.",
          "- Le score mitochondrial moyen ne reproduit pas la classification Mito-AML de l'article.",
          "", "## Prochaine étape", "",
          "Examiner la stabilité et les diagnostics des candidats, puis comparer des modèles cliniques, protéomiques et combinés "
          "dans une validation croisée imbriquée. La liste calculée ici ne sera pas utilisée comme présélection fixe avant cette validation.",
          "", "## Références", "",
          "- https://lifelines.readthedocs.io/en/latest/fitters/regression/CoxPHFitter.html",
          "- https://lifelines.readthedocs.io/en/latest/jupyter_notebooks/Proportional%20hazard%20assumption.html",
          "- https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways",
          "- https://reactome.org/download/index.html",
          "- https://www.uniprot.org/uniprotkb/Q969Z0/entry",
          "- Les URL exactes et empreintes des trois références locales figurent dans manifest.json."]
summary = "\n".join(lines) + "\n"
(OUT / "SYNTHESE.md").write_text(summary, encoding="utf-8")
display(Markdown(summary))
versions = {package: importlib.metadata.version(package) for package in ["lifelines", "pandas", "numpy", "scipy", "joblib", "matplotlib"]}
(OUT / "versions.json").write_text(json.dumps(versions, indent=2), encoding="utf-8")
print("Analyse terminée. Résultats, diagnostics, références et paramètres conservés.")

# %% [markdown]
# ## Refaire l'analyse
#
# Choisir l'interpréteur `.venv`. Les calculs sont réutilisés uniquement si leurs
# sources et paramètres sont inchangés. Le calcul complet peut prendre plusieurs minutes.
#
# ```powershell
# & '.venv/Scripts/python.exe' 'scripts/run_associations.py'
# & '.venv/Scripts/python.exe' 'scripts/execute_notebook.py' --source '02_associations_pronostiques.py' --timeout 1800
# ```
#
# Le code statistique est dans `src/aml_associations.py`. Les classeurs sources et
# la cohorte de validation ne sont jamais écrits par cette étape.
