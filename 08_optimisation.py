# %% [markdown]
# # Optimisation contrôlée : clinique, Target proteins, PCA et scores de voies
# 252 patients allemands regroupés ; validation interne répétée 3 × 5 × 3.
# Ce notebook lit les résultats enregistrés. Aucune nouvelle validation externe.

# %%
from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Markdown, Image
OUT = Path.cwd() / 'outputs/08_optimisation'
text = (OUT / 'SYNTHESE.md').read_text(encoding='utf8')
display(Markdown(text.replace('![Comparaison](figures/comparaison.png)','').replace('![Seuils](figures/seuils_cr1.png)','')))

# %% [markdown]
# ## Performances et stabilité
# Les points sont les moyennes de trois répétitions dépendantes. Les différences
# par rapport aux références cliniques de même famille sont dans le tableau apparié.

# %%
display(Image(filename=str(OUT / 'figures/comparaison.png')))
repeats = pd.read_csv(OUT / 'scores_par_repetition.csv')
display(repeats[repeats.cohort.eq('all')].round(3))
differences = pd.read_csv(OUT / 'differences_appariees.csv')
display(differences[differences.cohort.eq('all') & differences.metric.isin(['uno_cindex_36','brier','auc'])].round(3))

# %% [markdown]
# ## Réglage du seuil CR1
# AUC et Brier évaluent les probabilités. Le seuil modifie les décisions et leur
# sensibilité/spécificité. Il est choisi uniquement dans les plis internes.

# %%
display(Image(filename=str(OUT / 'figures/seuils_cr1.png')))
display(pd.read_csv(OUT / 'poids_classes_retenus.csv'))
display(pd.read_csv(OUT / 'choices.csv')[['repeat','fold','task','model','threshold','weight','selected_model']])

# %% [markdown]
# ## Analyse par cohorte et sélection de modèle
# La stratégie Inner-selected choisit aussi la famille/représentation dans les
# seuls plis internes. Le meilleur modèle du tableau global est un classement
# descriptif après observation, qui peut être optimiste.

# %%
scores = pd.read_csv(OUT / 'comparaison_modeles.csv')
for task in ['survival','remission']:
    display(scores[scores.task.eq(task) & ~scores.cohort.eq('all')].dropna(axis=1,how='all').round(3))
display(pd.read_csv(OUT / 'selection_strategie.csv'))

# %% [markdown]
# ## Voies biologiques et contrôles
# Les scores sont des moyennes d'abondance standardisée, sans pondération par
# l'issue. Ils ne mesurent pas directement l'activation d'une voie.

# %%
membership = pd.read_csv(OUT / 'pathway_membership.csv')
display(membership.groupby(['pathway','name']).available.agg(['sum','size']))
display(json.loads((OUT / 'verification.json').read_text()))
