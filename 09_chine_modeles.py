# %% [markdown]
# # Modèles chinois comparables aux analyses allemandes
# OS et EFS, 374 patients. CR1 indisponible.

# %%
from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Markdown, Image
OUT=Path.cwd()/'outputs/09_chine_modeles'
display(Markdown((OUT/'SYNTHESE.md').read_text(encoding='utf8')))

# %%
scores=pd.read_csv(OUT/'comparaison_modeles.csv',keep_default_na=False,na_values=[''])
for ep in ['OS','EFS']:
    display(scores[scores.endpoint.eq(ep)].round(3))
display(Image(filename=str(OUT/'figures/comparaison_optimisation.png')))

# %% [markdown]
# ## Stabilité et calibration
# Les répétitions sont dépendantes. Les écarts min/max ne sont pas des intervalles de confiance.

# %%
display(pd.read_csv(OUT/'differences_appariees.csv').round(4))
display(pd.read_csv(OUT/'calibration_descriptive.csv').round(3))

# %%
for ep in ['OS','EFS']:
    display(Image(filename=str(OUT/f'figures/shap_targets_{ep}.png')))
display(pd.read_csv(OUT/'pca_variance.csv').round(3))

# %%
display(json.loads((OUT/'verification.json').read_text(encoding='utf8')))
display(pd.read_csv(OUT/'pathway_membership.csv').groupby('pathway').size())
