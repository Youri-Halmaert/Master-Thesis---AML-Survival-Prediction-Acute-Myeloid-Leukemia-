# %% [markdown]
# # Cohorte chinoise : référence clinique et apport des protéines
#
# Analyse indépendante de l'Allemagne sur les 374 patients fournis.
# **OS est le critère principal ; EFS est secondaire et ne mesure pas la rémission CR1.**
# Les résultats présentés sont des validations internes imbriquées, pas une validation externe.
# Ce notebook restitue les calculs sauvegardés pour éviter de relancer un entraînement à chaque lecture.
#
# ## Protocole
# Âge + sexe + ELN 2017 ; comparaison Cox clinique, Cox protéomique elastic net,
# Cox combiné et Kaplan–Meier sans prédicteurs. Cinq partitions de test, trois partitions
# internes pour choisir la pénalisation. Les moyennes et écarts types de standardisation
# sont appris uniquement sur les patients d'entraînement de chaque partition.
# Les valeurs fournies sont conservées sans nouveau logarithme.
# Budget numérique : 10 000 itérations, tolérance 1e-6 ; toute non-convergence est rejetée.
# La tentative initiale à 200 000 itérations est archivée, incomplète, et ses résultats
# ne sont pas réutilisés. Cette révision de faisabilité numérique est documentée dans le protocole.
# Durées en jours confirmées par le tuteur, converties en mois par division par 30,4375.
# Probabilités à 12 et 24 mois ; C-index Uno à 36 mois, prenant en compte la censure.
#
# Les fichiers sources n'offrent ni CR1 ni deuxième cohorte chinoise indépendante.
# Le codage utilisé est 1=événement, 0=censure. La définition détaillée des événements EFS
# et le prétraitement initial restent à documenter ; le fichier protéomique est déjà corrigé des lots.

# %%
from pathlib import Path
import json
import pandas as pd
from IPython.display import display, Markdown, Image
ROOT = Path.cwd()
OUT = ROOT / 'outputs/05_chine_survie'
assert OUT.exists(), 'Exécuter depuis le dossier du projet.'
display(Markdown((OUT/'SYNTHESE.md').read_text(encoding='utf8')))

# %% [markdown]
# ## Population et disponibilité des critères
# Les sous-populations ci-dessous sont descriptives : le modèle principal utilise les 374 patients.
# SOC désigne la catégorie de traitement standard du fichier source ; non-APL exclut PML::RARA.
# L'âge, les traitements et les sous-types diffèrent de la cohorte allemande.

# %%
c = pd.read_csv(OUT/'clinique_source.csv')
display(pd.read_csv(OUT/'populations.csv'))
display(c[['Age','OS','EFS']].describe().round(1))
display(pd.crosstab(c['ELN_risk_2017'], c['Sex']))
display(c['Induction_group'].value_counts(dropna=False).rename('Effectif').to_frame())
display(pd.read_csv(OUT/'suivi_descriptif.csv').round(3))
display(Image(filename=str(OUT/'survie_descriptive.png')))
audit = pd.read_csv(OUT/'audit_proteines.csv')
display(pd.DataFrame({'Contrôle':['Groupes protéiques','Constantes globales','Valeur exacte répétée chez ≥ 50 % des patients'],
                      'Effectif':[len(audit),int(audit.sd.le(1e-12).sum()),int(audit.largest_exact_value_fraction.ge(.5).sum())]}))

# %% [markdown]
# ## Survie globale (OS) — analyse principale
# C-index élevé : meilleure discrimination. Brier faible : meilleures probabilités prédites.
# Les intervalles sont conditionnels aux modèles entraînés ; ils ne couvrent pas toute
# l'incertitude de sélection et de réentraînement. Aucun score d'entraînement n'est présenté
# comme une performance de validation.

# %%
display(pd.read_csv(OUT/'OS/resume.csv', keep_default_na=False).round(4))
display(pd.read_csv(OUT/'OS/comparaisons_appariees.csv').round(4))
display(Image(filename=str(OUT/'OS/performance.png')))
display(Image(filename=str(OUT/'OS/calibration.png')))

# %% [markdown]
# ## Survie sans événement (EFS) — analyse secondaire
# L'événement composite EFS est celui fourni par l'étude. Il ne permet pas de reconstruire
# le statut de rémission : pas de modèle CR1 ni d'AUC de rémission dans cette analyse.

# %%
display(pd.read_csv(OUT/'EFS/resume.csv', keep_default_na=False).round(4))
display(pd.read_csv(OUT/'EFS/comparaisons_appariees.csv').round(4))
display(Image(filename=str(OUT/'EFS/performance.png')))
display(Image(filename=str(OUT/'EFS/calibration.png')))

# %% [markdown]
# ## Stabilité et contrôles de validité
# Une protéine sélectionnée ne constitue pas à elle seule un biomarqueur validé.
# Les fréquences proviennent des cinq modèles externes de validation croisée.
# Les contrôles vérifient l'absence de chevauchement, les paramètres de standardisation,
# la reproduction des prédictions et le C-index de Harrell avec une bibliothèque indépendante.

# %%
for endpoint in ['OS','EFS']:
    display(Markdown(f'### {endpoint}'))
    display(pd.read_csv(OUT/endpoint/'nombre_proteines.csv'))
    candidates=pd.read_csv(OUT/endpoint/'candidats_admissibles.csv')
    display(candidates.groupby(['model','fraction'])[['eligible','selected']].sum())
    stability=pd.read_csv(OUT/endpoint/'stabilite_proteines.csv')
    display(stability.groupby('model',group_keys=False).head(12))
    display(pd.read_csv(OUT/endpoint/'support_suivi.csv').round(3))
    verification=json.loads((OUT/endpoint/'verification.json').read_text(encoding='utf8'))
    assert verification['passed']
    display(verification)

# %% [markdown]
# ## Reproduction
#
# - Calcul et sauvegarde des modèles : `.venv/Scripts/python.exe scripts/run_china_validation.py`
# - Vérification et rapport : `.venv/Scripts/python.exe scripts/report_china_validation.py`
# - Reconstruction/exécution de ce notebook : `.venv/Scripts/python.exe scripts/execute_notebook.py --source 05_chine_survie.py`
#
# Les modèles finaux sont entraînés sur tous les patients pour une éventuelle validation future.
# Ils ne sont pas validés à l'extérieur de cette cohorte. La normalisation initiale du fichier
# entier ne peut pas être reproduite dans les partitions : une limite à conserver dans les conclusions.
# Source publique : [matrice chinoise corrigée des lots](https://zenodo.org/records/14160480).
