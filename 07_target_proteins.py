# %% [markdown]
# # Clinical + Target proteins
# Deux panels fixés à partir de l'article : cinq marqueurs Mito de la figure 4D,
# et les cibles thérapeutiques BCL2/CD47. La clinique comprend âge, sexe, ELN et
# indicatrice de cohorte. Les cohortes allemandes sont regroupées (252 patients).
# Ce notebook présente les résultats enregistrés et ne réentraîne pas les modèles.

# %%
from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Markdown, Image
OUT = Path.cwd() / 'outputs/07_target_proteins'
display(Markdown((OUT / 'SYNTHESE.md').read_text(encoding='utf8').replace('![Comparaison](figures/comparison.png)', '')))
display(pd.read_csv(OUT / 'target_proteins.csv'))

# %% [markdown]
# ## Comparaison des panels et de toutes les protéines
# Mêmes patients test, mêmes partitions ; les cinq plis ne sont pas cinq
# expériences indépendantes. Aucune validation externe indépendante.

# %%
display(Image(filename=str(OUT / 'figures/comparison.png')))
scores = pd.read_csv(OUT / 'comparison_summary.csv', keep_default_na=False, na_values=[''])
display(scores[scores.cohort.eq('all') & scores.category.eq('Target proteins')].round(3))

# %% [markdown]
# ## Résultats par cohorte
# Les différences technologiques et de fréquence CR1 limitent le regroupement.
# Il n'y a que cinq non-rémissions dans l'ancienne cohorte de validation.

# %%
for task in ['survival', 'remission']:
    display(scores[scores.task.eq(task) & ~scores.cohort.eq('all') &
                   (scores.category.eq('Target proteins') | scores.model.eq('clinical'))].dropna(axis=1, how='all').round(3))

# %% [markdown]
# ## SHAP des panels
# Explications sur les patients hors entraînement. Valeurs positives : risque accru
# pour le prédicteur Cox/RSF, rémission plus probable pour la logistique/forêt CR1.
# Les échelles diffèrent selon le modèle. Les forêts utilisent une approximation
# Monte Carlo ; chaque protéine est expliquée individuellement dans ces petits panels.

# %%
for task in ['survival', 'remission']:
    for panel in ['mito_panel_5', 'therapeutic_targets_2']:
        for family in ['linear', 'pca', 'forest']:
            display(Image(filename=str(OUT / f'figures/shap_{task}_target_{panel}_{family}.png')))

# %% [markdown]
# ## Contrôles et réglages retenus
# Le panel réduit Mito n'est pas la signature complète de 31 protéines. La sélection
# publiée sur les mêmes cohortes empêche de considérer ces résultats comme une
# validation indépendante du panel. Une PCA conservant toutes les composantes ne
# réduit pas la dimension.

# %%
display(pd.read_csv(OUT / 'choices.csv'))
display(pd.read_csv(OUT / 'pca_variance.csv').round(3))
display(pd.read_csv(OUT / 'shap_checks.csv'))
display(json.loads((OUT / 'verification.json').read_text()))
