# %% [markdown]
# # Données imputées : sexe, survie, rémission et validation allemande
#
# Cette étape utilise les 177 patients de découverte et le protéome imputé.
# La référence clinique contient l'âge, le sexe et ELN. Les modèles contenant
# les protéines utilisent les 3 823 gènes appariés entre les cohortes.
#
# Les résultats ci-dessous proviennent d'une procédure figée avant évaluation
# des 75 patients. Les détails sont dans PROTOCOLE_04_IMPUTE_VALIDATION.md.
# Ce notebook affiche les résultats enregistrés ; il ne réentraîne pas les modèles.

# %%
from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Markdown, Image
ROOT=Path.cwd()
if not (ROOT/'outputs').exists():
    ROOT=ROOT.parent
OUT=ROOT/'outputs/04_impute_sexe_remission_validation'
def read_results(name):
    return pd.read_csv(OUT/name,keep_default_na=False).replace({'model':{'null':'Sans prédicteurs'}})
verification=json.loads((OUT/'verification.json').read_text(encoding='utf8'))
assert verification['status']=='passed'
display(Markdown('## Protocole et résultats'))
display(Markdown((OUT/'SYNTHESE.md').read_text(encoding='utf8')))

# %% [markdown]
# ## Comparaisons internes
#
# Validation croisée imbriquée à cinq partitions externes et trois internes.
# Le scaling est ajusté dans chaque apprentissage. Les scores moyens des
# partitions ne sont pas des estimations issues de cinq expériences indépendantes.

# %%
display(read_results('survie_interne_resume.csv'))
display(read_results('remission_interne_resume.csv'))

# %% [markdown]
# ## Validation sur les 75 patients
#
# Une seule harmonisation : z-scores par protéine dans chaque cohorte.
# Les caractéristiques protéomiques des 75 patients servent au scaling,
# sans leurs issues. Il s'agit d'une adaptation transductive à une cohorte.
# Les probabilités absolues de survie ne sont pas recalibrées sur la validation.

# %%
display(read_results('survie_validation_metriques.csv'))
display(read_results('remission_validation_metriques.csv'))
display(read_results('incertitude_validation.csv'))
display(Image(filename=str(OUT/'figures/survie_validation.png')))
display(Image(filename=str(OUT/'figures/calibration_survie.png')))
display(Image(filename=str(OUT/'figures/remission_validation.png')))

# %% [markdown]
# ## Contrôles de séparation et de verrouillage
#
# Les prédictions externes ont été sauvegardées avant le chargement de leurs
# issues dans cette procédure. Les résultats publiés et certaines descriptions
# des cohortes étaient déjà connus. Les intervalles bootstrap sont conditionnels
# aux modèles et au scaling cible déjà fixés.

# %%
display(pd.Series(verification))
display(pd.Series(json.loads((OUT/'model_lock.json').read_text(encoding='utf8'))))
display(pd.Series(json.loads((OUT/'external_receipt.json').read_text(encoding='utf8'))))
