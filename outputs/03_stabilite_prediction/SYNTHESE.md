# Stabilité et validation prédictive interne

## Protocole

- 174 patients, 66 décès ; exclusions provisoires F11, F86 et F132.
- Validation croisée imbriquée : cinq partitions externes, trois répétitions, trois partitions internes.
- Partitions communes, stratifiées sur décès/censure et ELN.
- Filtres, imputation médiane, standardisation et pénalisation appris dans chaque apprentissage.
- Tout le protéome non imputé en entrée : les sept associations précédentes ne présélectionnent pas les modèles.
- Comparateurs : Kaplan-Meier sans prédicteurs, Cox clinique, Cox Elastic Net protéomique et combiné.
- Âge et ELN non pénalisés dans le combiné ; parcimonie parmi les scores internes à 0,01 du meilleur.

## Performances moyennes des partitions externes

| Modèle | C-index Uno à 36 mois | Brier à 12 mois | Brier à 24 mois | Brier intégré 12-24 mois | Protéines sélectionnées, médiane |
| --- | ---: | ---: | ---: | ---: | ---: |
| Kaplan-Meier | 0.500 | 0.184 | 0.226 | 0.210 | 0 |
| Clinique | 0.735 | 0.154 | 0.189 | 0.174 | 0 |
| Protéomique | 0.620 | 0.192 | 0.233 | 0.218 | 7 |
| Combiné | 0.753 | 0.147 | 0.182 | 0.167 | 1 |

- Combiné moins clinique : différence moyenne de C-index = +0.018 ; différence de Brier à 24 mois = -0.007.
- Un C-index plus élevé et un Brier plus faible sont préférables.
- Les quinze partitions ne sont pas indépendantes. Leur dispersion n'est pas un intervalle de confiance ni une preuve de supériorité.
- Les scores portent sur les horizons fixés ; la censure est pondérée à partir de l'apprentissage. Une censure administrative à 48 mois est appliquée pour les métriques seulement.
- Reprise numérique : huit choix internes terminés ont été conservés avec leur provenance ; le détail de leurs réglages écartés et leurs messages numériques n'ont pas été conservés. Les sept autres grilles sont complètes. Toutes les prédictions externes ont été recalculées avec un chemin de pénalisation progressif, sans utiliser les résultats des tests pour choisir les paramètres.
- La pondération de censure suppose une censure non informative.

## Interprétation

Dans ce protocole, le modèle protéomique seul obtient des performances moyennes inférieures au modèle âge + ELN. Ajouter les protéines au modèle clinique améliore modestement le classement du risque et l'erreur des probabilités. Cela motive une étude de validation externe, sans démontrer à ce stade une supériorité reproductible.

PTDSS2 est sélectionnée dans 14 des 15 apprentissages des deux modèles Elastic Net. Le modèle combiné retient une médiane d'une protéine, avec une plage de zéro à quatorze. PTDSS2 constitue le candidat le plus régulier de cette analyse ; sa contribution devra être confirmée indépendamment.

## Stabilité

- Les fréquences Elastic Net décrivent quinze apprentissages qui se recouvrent ; les protéines corrélées peuvent se substituer.
- Bootstrap : 150 rééchantillonnages, conditionnels aux sept candidats sélectionnés auparavant.
- Les percentiles bootstrap sont descriptifs et ne corrigent pas le biais de sélection initial.
- Un réajustement de PTDSS2 avec avertissement de convergence est exclu du résumé : 149 résultats valides pour PTDSS2, 150 pour chacun des six autres candidats.
- LSS : coefficient positif dans 100.0% des 150 bootstraps valides ; sélection combinée dans 1/15 apprentissages.
- CTSC : coefficient positif dans 100.0% des 150 bootstraps valides ; sélection combinée dans 0/15 apprentissages.
- WDR75 : coefficient positif dans 100.0% des 150 bootstraps valides ; sélection combinée dans 1/15 apprentissages.
- TBRG4 : coefficient positif dans 100.0% des 150 bootstraps valides ; sélection combinée dans 0/15 apprentissages.
- LMF2 : coefficient positif dans 100.0% des 150 bootstraps valides ; sélection combinée dans 1/15 apprentissages.
- PTDSS2 : coefficient positif dans 100.0% des 149 bootstraps valides ; sélection combinée dans 14/15 apprentissages.
- VAPA : coefficient positif dans 100.0% des 150 bootstraps valides ; sélection combinée dans 1/15 apprentissages.

## Limites et prochaine étape

La calibration est explorée par tertiles des probabilités hors apprentissage moyennées par patient. Ces résultats sont une validation interne de la procédure, pas une validation externe ni un outil clinique.

La prochaine étape est de fixer une procédure finale puis d'étudier la compatibilité technique avec la cohorte de validation (intensités label-free versus rapports SILAC) avant une évaluation externe. Les résultats externes ne devront pas servir à choisir le modèle.

## Références

- https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.linear_model.CoxnetSurvivalAnalysis.html
- https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html
- https://scikit-learn.org/stable/common_pitfalls.html
