# %% [markdown]
# # Stabilité des candidats et première validation prédictive interne
#
# **Objectif :** distinguer des associations observées dans la cohorte de la
# capacité à prédire la survie d'un patient tenu à l'écart de l'apprentissage.
# L'analyse utilise les mêmes 174 patients, après exclusion provisoire de F11,
# F86 et F132. La cohorte externe reste réservée pour une étape ultérieure.
#
# Deux analyses complémentaires : bootstrap conditionnel des sept candidats
# déjà identifiés et comparaison prédictive avec sélection des protéines refaite
# à l'intérieur de la validation croisée. Les résultats ont leur propre dossier.

# %%
from pathlib import Path
import sys

from IPython.display import Image, Markdown, display
from lifelines import KaplanMeierFitter
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path.cwd()
if not (ROOT / "Data S1 Discovery Cohort.xlsx").exists():
    ROOT = next(parent for parent in ROOT.parents if (parent / "Data S1 Discovery Cohort.xlsx").exists())
sys.path.insert(0, str(ROOT))
from src.aml_prediction import CONFIG, run_prediction

OUT = ROOT / "outputs" / "03_stabilite_prediction"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 180, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.2, "axes.titleweight": "bold"})
MODEL_NAMES = {"KM": "Kaplan-Meier", "clinical": "Clinique", "proteomic": "Protéomique", "combined": "Combiné"}
MODEL_COLORS = {"KM": "#8598a8", "clinical": "#356589", "proteomic": "#c08624", "combined": "#21856b"}
MODEL_ORDER = ["KM", "clinical", "proteomic", "combined"]


def read_table(name):
    try:
        return pd.read_csv(OUT / name)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def show_figure(fig, name):
    fig.savefig(FIG / name, bbox_inches="tight", facecolor="white")
    display(Image(filename=str(FIG / name)))
    plt.close(fig)


display(pd.Series(CONFIG, name="Protocole fixé").to_frame())

# %% [markdown]
# ## 1. Validation croisée imbriquée et absence de fuite
#
# - Trois répétitions de cinq partitions externes : chaque patient est évalué une
#   fois par répétition. Les partitions sont partagées entre les modèles et
#   stratifiées conjointement sur décès/censure et catégorie ELN.
# - Trois partitions internes dans chaque apprentissage externe choisissent la
#   pénalisation. Le test externe ne participe ni au choix des paramètres ni au
#   prétraitement.
# - Le protéome **non imputé complet** est fourni à la procédure. Chaque
#   apprentissage interne ou externe calcule son propre filtre : au moins 80 %
#   de mesures observées et variance positive. La médiane d'imputation, le
#   centrage et la standardisation sont également appris sur ce seul sous-ensemble.
# - Le modèle clinique est un Cox âge + ELN, non pénalisé. Les modèles protéomique
#   et combiné sont des Cox Elastic Net. Dans le combiné, les trois covariables
#   cliniques sont toujours incluses et non pénalisées.
# - Deux mélanges L1/L2 (0,5 et 0,9) et sept fractions de la pénalisation maximale
#   sont considérés. Cette pénalisation maximale est estimée séparément dans
#   chaque apprentissage. La grille ne provient pas d'un ajustement global.
# - Parmi les réglages ayant terminé les trois validations internes, on retient
#   le moins de protéines possible dans une marge de 0,01 du meilleur C-index
#   moyen. Cette règle de parcimonie est fixée avant les résultats externes.
# - Les réglages non convergés ne sont pas utilisés. Si un chemin conjoint
#   rencontre une difficulté numérique, les mêmes pénalisations sont réajustées
#   séparément ; les problèmes sont consignés.
#
# **La liste des sept protéines de l'étape précédente n'est pas utilisée pour
# présélectionner les entrées des modèles prédictifs.** Elle intervient seulement
# dans l'étude conditionnelle de stabilité et comme annotation des résultats.
#
# **Traçabilité de la reprise numérique :** après un arrêt du solveur, les choix
# internes déjà terminés pour huit partitions ont été conservés avec leurs
# scores, le protocole et les empreintes des sources. Le détail des réglages
# écartés et leurs messages numériques n'ont pas été sauvegardés pour ces huit partitions. Les sept autres
# partitions disposent de leur grille interne complète. Toutes les prédictions
# externes ont été recalculées avec un chemin de pénalisation allant du plus
# fort au réglage retenu. Aucun résultat du test externe ne guide cette reprise.
# Les fichiers `provenance_reprise.json`,
# `parametres_partitions_terminees_avant_reprise.csv` et `moteur_avant_reprise.py`
# documentent les calculs conservés ; `choice_origin` les distingue dans la
# table des choix. Les partitions terminées sont désormais sauvegardées.

# %%
manifest = run_prediction(ROOT)
metrics = read_table("metriques_partitions.csv")
comparison = read_table("comparaison_modeles.csv").set_index("model").reindex(MODEL_ORDER)
repeat_metrics = read_table("metriques_par_repetition.csv")
differences = read_table("differences_appariees.csv")
selection = read_table("stabilite_selection_proteines.csv")
previous = read_table("selection_candidats_precedents.csv")
bootstrap = read_table("bootstrap_candidats_resume.csv")
calibration = read_table("calibration_24_mois.csv")
predictions = read_table("predictions_hors_apprentissage.csv")
average_predictions = read_table("predictions_moyennes_patients.csv")
messages = read_table("messages_numeriques.csv")

assert manifest["n_patients"] == 174 and manifest["n_events"] == 66
assert manifest["n_outer_partitions"] == 15
assert len(metrics) == 15 * 4
assert not predictions.duplicated(["repeat", "model", "ID"]).any()
assert predictions.groupby(["model", "ID"]).size().eq(3).all()
assert average_predictions["n_predictions"].eq(3).all()
assert not manifest["validation_cohort_used"]
assert manifest["selection_did_not_use_previous_significant_list"]
display(comparison.round(4))
display(repeat_metrics.round(4))

# %% [markdown]
# ## 2. Métriques de survie et limites de leur précision
#
# - **C-index de Uno jusqu'à 36 mois** : classement du risque, pondéré pour la
#   censure. Une valeur plus élevée est meilleure ; 0,5 correspond à des risques
#   non discriminants. Le Kaplan-Meier global sert de référence sans prédicteurs.
# - **Brier à 12 et 24 mois** : erreur des probabilités prédites, pondérée pour la
#   censure. Une valeur plus faible est meilleure.
# - **Brier intégré de 12 à 24 mois** : moyenne temporelle de cette erreur sur la
#   deuxième année. Les probabilités sont évaluées sur une grille mensuelle.
#
# La distribution de censure est estimée sur l'apprentissage de chaque partition.
# Pour le calcul des métriques seulement, les durées au-delà de 48 mois sont
# censurées administrativement à 48 mois, afin de rester dans un support commun.
# Les modèles restent entraînés avec les durées originales. La période de classement
# et les horizons de probabilité sont fixés à l'avance.
# La pondération suppose une censure non informative ; une censure dépendant
# du pronostic pourrait biaiser ces estimations.
#
# Les partitions répétées se recouvrent : leur écart-type est une **dispersion
# descriptive**, pas un intervalle de confiance obtenu avec quinze observations
# indépendantes. Les différences entre modèles sont calculées sur les mêmes
# partitions. Aucun test de supériorité ni intervalle artificiellement étroit
# n'est déduit de ces quinze scores.

# %%
display(differences.round(4))
fig, axes = plt.subplots(1, 3, figsize=(14, 5))
for ax, column, title, label in [
    (axes[0], "uno_cindex_36", "Classement du risque", "C-index de Uno (0-36 mois)"),
    (axes[1], "brier_24", "Probabilités à deux ans", "Score de Brier à 24 mois"),
    (axes[2], "ibs_12_24", "Erreur sur la deuxième année", "Brier intégré (12-24 mois)"),
]:
    groups = [metrics.loc[metrics["model"].eq(kind), column].to_numpy() for kind in MODEL_ORDER]
    box = ax.boxplot(groups, tick_labels=[MODEL_NAMES[k] for k in MODEL_ORDER], patch_artist=True, widths=0.5,
                     showfliers=False)
    for patch, kind in zip(box["boxes"], MODEL_ORDER):
        patch.set_facecolor(MODEL_COLORS[kind]); patch.set_alpha(0.25)
    for position, (kind, values) in enumerate(zip(MODEL_ORDER, groups), 1):
        jitter = np.linspace(-0.12, 0.12, len(values))
        ax.scatter(position + jitter, values, color=MODEL_COLORS[kind], s=18, alpha=0.8)
    ax.set(title=title, ylabel=label)
    ax.tick_params(axis="x", rotation=20)
axes[0].axhline(0.5, color="#777777", linestyle="--", linewidth=0.8)
fig.suptitle("Quinze partitions externes : dispersion descriptive des performances", fontsize=13)
fig.tight_layout()
show_figure(fig, "01_comparaison_modeles.png")

# %%
brier_curves = read_table("courbes_brier.csv")
fig, ax = plt.subplots(figsize=(9, 5))
for kind in MODEL_ORDER:
    curve = brier_curves.loc[brier_curves["model"].eq(kind)].groupby("month")["brier"].mean()
    ax.plot(curve.index, curve, color=MODEL_COLORS[kind], marker="o", markersize=3, label=MODEL_NAMES[kind])
ax.set(xlabel="Temps depuis le diagnostic (mois)", ylabel="Brier moyen des partitions externes",
       title="Erreur des probabilités de survie pendant la deuxième année")
ax.legend()
fig.tight_layout()
show_figure(fig, "02_brier_temporel.png")

# %% [markdown]
# ## 3. Calibration à deux ans
#
# Pour chaque patient, les trois probabilités obtenues hors apprentissage sont
# moyennées. Les patients sont ensuite répartis en trois groupes selon leur
# probabilité de survie prédite à 24 mois, sans consulter les décès pour former
# les groupes. La probabilité moyenne est comparée à Kaplan-Meier dans chaque
# groupe. Les intervalles portent sur le Kaplan-Meier observé.
#
# Cette calibration décrit les prédictions agrégées de la procédure répétée.
# Elle reste approximative avec 174 patients et ne remplace pas une validation
# externe de calibration. Aucun ajustement du modèle n'utilise ces courbes.

# %%
display(calibration.loc[calibration["model"].ne("KM")].round(3))
fig, ax = plt.subplots(figsize=(7, 6))
ax.plot([0, 1], [0, 1], color="#777777", linestyle="--", label="Accord parfait")
for kind in ["clinical", "proteomic", "combined"]:
    table = calibration.loc[calibration["model"].eq(kind)]
    ax.errorbar(table["predicted_survival_24"], table["observed_KM_survival_24"],
                yerr=[table["observed_KM_survival_24"] - table["observed_KM_ci_low"],
                      table["observed_KM_ci_high"] - table["observed_KM_survival_24"]],
                fmt="o-", capsize=3, color=MODEL_COLORS[kind], label=MODEL_NAMES[kind])
ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Survie prédite moyenne à 24 mois",
       ylabel="Survie observée Kaplan-Meier à 24 mois", title="Calibration descriptive par tertile")
ax.legend()
fig.tight_layout()
show_figure(fig, "03_calibration_24_mois.png")

# %% [markdown]
# ## 4. Stabilité de la sélection dans les modèles prédictifs
#
# La fréquence de sélection compte les quinze apprentissages externes, avec leurs
# paramètres choisis dans les validations internes. Elle n'est pas une probabilité
# de causalité ni une proportion de réplications indépendantes. Les apprentissages
# se recouvrent fortement. Un groupe qui ne passe pas le filtre d'un apprentissage
# compte comme non sélectionné ; sa fréquence d'éligibilité est également fournie.
#
# Des protéines corrélées peuvent se substituer dans l'Elastic Net. Une association
# individuelle significative ne garantit donc pas une sélection fréquente, ni un
# gain prédictif par rapport à l'âge et ELN.

# %%
display(previous[["model", "PG.Genes", "eligible_folds", "selected_folds", "selection_fraction_all_folds",
                  "positive_fraction_when_selected"]].sort_values(["model", "selected_folds"], ascending=[True, False]))
display(selection.loc[selection["selected_folds"] > 0].groupby("model").head(12)[
    ["model", "PG.Genes", "protein_group", "selected_folds", "eligible_folds", "previous_candidate"]])
fig, axes = plt.subplots(1, 2, figsize=(13, 6))
for ax, kind in zip(axes, ["proteomic", "combined"]):
    table = selection.loc[selection["model"].eq(kind) & selection["selected_folds"].gt(0)].head(12).iloc[::-1]
    if len(table):
        labels = [str(r["PG.Genes"])[:30] if pd.notna(r["PG.Genes"]) else r["protein_group"] for _, r in table.iterrows()]
        ax.barh(labels, table["selection_fraction_all_folds"], color=MODEL_COLORS[kind])
    else:
        ax.text(0.5, 0.5, "Aucune protéine sélectionnée", transform=ax.transAxes, ha="center")
    ax.set(xlim=(0, 1), xlabel="Fraction des 15 apprentissages externes", title=MODEL_NAMES[kind])
fig.suptitle("Sélection Elastic Net : groupes les plus fréquemment retenus", fontsize=13)
fig.tight_layout()
show_figure(fig, "04_stabilite_selection.png")

# %% [markdown]
# ## 5. Bootstrap conditionnel des sept associations précédentes
#
# Cent cinquante rééchantillonnages de patients avec remise réajustent les sept
# Cox âge + ELN, avec mesures observées et standardisation dans chaque échantillon.
# Les états numériques, signes et HR sont conservés.
#
# **Cette étude est conditionnelle à la liste sélectionnée sur la cohorte entière.**
# Elle ne répète pas la recherche de significativité sur toutes les protéines et
# ne corrige pas le biais de sélection initial. Les percentiles des HR sont des
# distributions descriptives, pas des intervalles confirmatoires post-sélection.
# La fréquence de p nominale < 0,05 n'est pas une nouvelle FDR.

# %%
display(bootstrap.round(4))
fig, ax = plt.subplots(figsize=(10, 5.5))
table = bootstrap.sort_values("HR_median").copy()
for i, (_, row) in enumerate(table.iterrows()):
    ax.errorbar(row["HR_median"], i,
                xerr=[[row["HR_median"] - row["HR_percentile_025"]],
                      [row["HR_percentile_975"] - row["HR_median"]]],
                fmt="o", capsize=3, color="#356589")
ax.axvline(1, color="#777777", linestyle="--")
ax.set_yticks(np.arange(len(table)), [f"{r['PG.Genes']} (positif : {r['positive_coef_fraction_valid']:.0%})" for _, r in table.iterrows()])
ax.set_xscale("log")
ax.set(xlabel="HR médian et percentiles 2,5-97,5 % des rééchantillonnages",
       title="Bootstrap conditionnel des candidats : distribution descriptive")
fig.tight_layout()
show_figure(fig, "05_bootstrap_candidats.png")

# %% [markdown]
# ## 6. Contrôles numériques et conclusion de cette étape
#
# Les messages du solveur sont consignés. Des coefficients tous nuls à forte
# pénalisation correspondent à un modèle sans protéines et peuvent être un choix
# valide de la validation interne. Un ajustement non convergé n'est pas utilisé.
# Les identifiants de chaque partition sont conservés pour contrôler leur séparation.

# %%
display(Markdown(f"Messages numériques consignés : **{len(messages)}**."))
if len(messages):
    display(messages.head(12))
clinical_row = comparison.loc["clinical"]
combined_row = comparison.loc["combined"]
delta_c = combined_row["cindex_mean"] - clinical_row["cindex_mean"]
delta_b = combined_row["brier24_mean"] - clinical_row["brier24_mean"]
lines = [
    "# Stabilité et validation prédictive interne", "",
    "## Protocole", "",
    "- 174 patients, 66 décès ; exclusions provisoires F11, F86 et F132.",
    "- Validation croisée imbriquée : cinq partitions externes, trois répétitions, trois partitions internes.",
    "- Partitions communes, stratifiées sur décès/censure et ELN.",
    "- Filtres, imputation médiane, standardisation et pénalisation appris dans chaque apprentissage.",
    "- Tout le protéome non imputé en entrée : les sept associations précédentes ne présélectionnent pas les modèles.",
    "- Comparateurs : Kaplan-Meier sans prédicteurs, Cox clinique, Cox Elastic Net protéomique et combiné.",
    "- Âge et ELN non pénalisés dans le combiné ; parcimonie parmi les scores internes à 0,01 du meilleur.",
    "", "## Performances moyennes des partitions externes", "",
    "| Modèle | C-index Uno à 36 mois | Brier à 12 mois | Brier à 24 mois | Brier intégré 12-24 mois | Protéines sélectionnées, médiane |",
    "| --- | ---: | ---: | ---: | ---: | ---: |",
]
for kind, row in comparison.iterrows():
    lines.append(f"| {MODEL_NAMES[kind]} | {row['cindex_mean']:.3f} | {row['brier12_mean']:.3f} | "
                 f"{row['brier24_mean']:.3f} | {row['ibs_mean']:.3f} | {row['selected_median']:.0f} |")
lines += ["", f"- Combiné moins clinique : différence moyenne de C-index = {delta_c:+.3f} ; "
          f"différence de Brier à 24 mois = {delta_b:+.3f}.",
          "- Un C-index plus élevé et un Brier plus faible sont préférables.",
          "- Les quinze partitions ne sont pas indépendantes. Leur dispersion n'est pas un intervalle de confiance ni une preuve de supériorité.",
          "- Les scores portent sur les horizons fixés ; la censure est pondérée à partir de l'apprentissage. "
          "Une censure administrative à 48 mois est appliquée pour les métriques seulement.",
          "- Reprise numérique : huit choix internes terminés ont été conservés avec leur provenance ; "
          "le détail de leurs réglages écartés et leurs messages numériques n'ont pas été conservés. Les sept autres grilles sont complètes. "
          "Toutes les prédictions externes ont été recalculées avec un chemin de pénalisation progressif, "
          "sans utiliser les résultats des tests pour choisir les paramètres.",
          "- La pondération de censure suppose une censure non informative.",
          "", "## Interprétation", "",
          "Dans ce protocole, le modèle protéomique seul obtient des performances moyennes inférieures au modèle âge + ELN. "
          "Ajouter les protéines au modèle clinique améliore modestement le classement du risque et l'erreur des probabilités. "
          "Cela motive une étude de validation externe, sans démontrer à ce stade une supériorité reproductible.",
          "", "PTDSS2 est sélectionnée dans 14 des 15 apprentissages des deux modèles Elastic Net. "
          "Le modèle combiné retient une médiane d'une protéine, avec une plage de zéro à quatorze. "
          "PTDSS2 constitue le candidat le plus régulier de cette analyse ; sa contribution devra être confirmée indépendamment.",
          "", "## Stabilité", "",
          "- Les fréquences Elastic Net décrivent quinze apprentissages qui se recouvrent ; les protéines corrélées peuvent se substituer.",
          "- Bootstrap : 150 rééchantillonnages, conditionnels aux sept candidats sélectionnés auparavant.",
          "- Les percentiles bootstrap sont descriptifs et ne corrigent pas le biais de sélection initial.",
          "- Un réajustement de PTDSS2 avec avertissement de convergence est exclu du résumé : "
          "149 résultats valides pour PTDSS2, 150 pour chacun des six autres candidats."]
for _, row in bootstrap.iterrows():
    selected_count = previous.loc[previous["model"].eq("combined") & previous["protein_group"].eq(row["protein_group"]), "selected_folds"].iloc[0]
    lines.append(f"- {row['PG.Genes']} : coefficient positif dans {row['positive_coef_fraction_valid']:.1%} des "
                 f"{int(row['n_valid'])} bootstraps valides ; sélection combinée dans {int(selected_count)}/15 apprentissages.")
lines += ["", "## Limites et prochaine étape", "",
          "La calibration est explorée par tertiles des probabilités hors apprentissage moyennées par patient. "
          "Ces résultats sont une validation interne de la procédure, pas une validation externe ni un outil clinique.",
          "", "La prochaine étape est de fixer une procédure finale puis d'étudier la compatibilité technique avec la cohorte de validation "
          "(intensités label-free versus rapports SILAC) avant une évaluation externe. Les résultats externes ne devront pas servir à choisir le modèle.",
          "", "## Références", "",
          "- https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.linear_model.CoxnetSurvivalAnalysis.html",
          "- https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html",
          "- https://scikit-learn.org/stable/common_pitfalls.html"]
summary = "\n".join(lines) + "\n"
(OUT / "SYNTHESE.md").write_text(summary, encoding="utf-8")
display(Markdown(summary))
print("Validation interne terminée ; sources conservées et cohorte externe non utilisée.")

# %% [markdown]
# ## Refaire l'analyse
#
# ```powershell
# & '.venv/Scripts/python.exe' 'scripts/run_prediction.py'
# & '.venv/Scripts/python.exe' 'scripts/execute_notebook.py' --source '03_stabilite_prediction.py' --timeout 1800
# ```
#
# Le manifeste identifie les données, le code, les versions et les paramètres.
# Les résultats ne sont réutilisés que si ces éléments sont inchangés. Les choix
# internes, messages numériques et identifiants des partitions restent disponibles.
