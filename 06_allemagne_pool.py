# %% [markdown]
# # Allemagne regroupée : PCA, Random Forest et SHAP
# 252 patients : 177 de découverte et 75 de l'ancienne validation.
# **Cette analyse est exploratoire : il ne reste pas de validation externe indépendante.**
# Les deux tâches sont la survie globale et la rémission CR1. Ce notebook lit les résultats
# enregistrés ; il ne lance aucun entraînement.

# %%
from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Markdown, Image
ROOT = Path.cwd()
OUT = ROOT / 'outputs/06_allemagne_pool'
display(Markdown((OUT / 'SYNTHESE.md').read_text(encoding='utf8').replace('![Comparaison](figures/comparaison.png)', '')))

# %% [markdown]
# ## Comparaison sur les mêmes partitions
# Les points représentent les cinq plis, pas cinq expériences indépendantes.

# %%
display(Image(filename=str(OUT / 'figures/comparaison.png')))
scores = pd.read_csv(OUT / 'comparaison_modeles.csv', keep_default_na=False, na_values=[''])
display(scores[scores.cohort.eq('all')].dropna(axis=1, how='all').round(3))

# %% [markdown]
# ## Vérification de l'effet de cohorte
# La distribution de CR1 est très différente dans les deux cohortes. Les scores
# ci-dessous sont calculés par pli puis moyennés ; la spécificité dans l'ancienne
# validation repose sur seulement cinq non-rémissions au total.

# %%
display(pd.read_csv(OUT / 'effectifs_cohortes.csv'))
for task in ['survival', 'remission']:
    display(scores[scores.task.eq(task) & ~scores.cohort.eq('all')].dropna(axis=1, how='all').round(3))

# %% [markdown]
# ## SHAP : modèles linéaires et PCA
# Calcul exact pour le prédicteur Cox (positif = risque accru) ou les log-odds CR1
# (positif = rémission plus probable), avec référence d'entraînement.
# PCA + modèle linéaire est réexprimé dans l'espace des protéines avant le calcul.
# Ces valeurs décrivent le modèle et ne prouvent pas un effet causal.

# %%
display(pd.read_csv(OUT / 'pca_variance.csv').round(3))
for task in ['survival', 'remission']:
    for name in ['linear_proteomic', 'pca_proteomic', 'pca_combined']:
        display(Image(filename=str(OUT / f'figures/shap_{task}_{name}.png')))

# %% [markdown]
# ## SHAP des forêts : approximation par groupes
# Quinze protéines sélectionnées par les arbres d'entraînement, variables cliniques
# séparées, autres protéines regroupées. Ce jeu de groupes est différent du jeu
# individuel à 3 823 protéines. Les groupes peuvent varier selon le pli.
# Les valeurs sont sur le risque RSF ou la probabilité CR1, et ne se comparent pas
# aux amplitudes des explications linéaires. Les erreurs Monte Carlo sont exportées.

# %%
for task in ['survival', 'remission']:
    for name in ['forest_proteomic', 'forest_combined']:
        display(Image(filename=str(OUT / f'figures/shap_{task}_{name}.png')))
display(pd.read_csv(OUT / 'shap_checks.csv').round(6))

# %% [markdown]
# ## Traçabilité
# Le protocole est dans PROTOCOLE_06_ALLEMAGNE_POOL.md. Les anciennes analyses sont
# conservées séparément. Aucun score externe ancien n'entre dans le réglage interne.

# %%
display(pd.read_csv(OUT / 'choices.csv'))
display(json.loads((OUT / 'verification.json').read_text()))
