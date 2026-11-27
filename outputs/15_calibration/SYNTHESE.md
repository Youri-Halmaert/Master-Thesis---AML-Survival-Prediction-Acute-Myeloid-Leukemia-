# Calibration du modèle regroupé à 12 et 24 mois

Avec la durée principale à 24 mois, le modèle à base commune surestime la survie dans BeatAML et CPTAC. Le modèle stratifié réduit l’écart moyen dans les deux cohortes. Dans CPTAC, la surestimation passe d’environ 18 à 3 points de pourcentage. Dans BeatAML, la survie prédite passe de 51,4 % à 41,1 %, pour une estimation observée de 43,8 %.

Chaque probabilité provient du modèle entraîné sur les quatre autres plis. La comparaison porte sur le Cox clinique + cinq composantes protéomiques de l’étape 14, avec pénalité fixée à 10. Chaque patient a une prédiction par modèle et définition de suivi. Les probabilités ont permis de reproduire les quatre métriques archivées dans chacun des 80 cas (pli, étude, durée, risque de base).

## Survie observée et prédite

Les pourcentages prédits sont les moyennes des probabilités individuelles. La survie observée est estimée par Kaplan–Meier en tenant compte de la censure. La colonne « À risque » compte les patients encore suivis juste avant l’horizon. Une prédiction supérieure à KM correspond à une surestimation de la survie moyenne.

| cohorte | mois | n | À risque | KM (%) | Base commune (%) | Base par étude (%) |
|---|---|---|---|---|---|---|
| Allemagne | 12 | 252 | 176 | 76,5 | 68,7 | 76,4 |
| Allemagne | 24 | 252 | 139 | 65,8 | 54,6 | 65,6 |
| BeatAML | 12 | 127 | 60 | 57,1 | 65,4 | 55,3 |
| BeatAML | 24 | 127 | 38 | 43,8 | 51,4 | 41,1 |
| CPTAC | 12 | 159 | 74 | 54,4 | 62,6 | 55,8 |
| CPTAC | 24 | 159 | 25 | 29,8 | 47,7 | 32,9 |
| Chine | 12 | 374 | 257 | 74,1 | 73,3 | 73,9 |
| Chine | 24 | 374 | 113 | 62,8 | 60,9 | 62,7 |

## Sensibilité à la durée CPTAC

| cible | mois | n | À risque | KM (%) | Base commune (%) | Base par étude (%) |
|---|---|---|---|---|---|---|
| alternatif | 12 | 159 | 57 | 44,2 | 60,3 | 45,5 |
| alternatif | 24 | 159 | 24 | 31,2 | 47,6 | 33,2 |
| principal | 12 | 159 | 74 | 54,4 | 62,6 | 55,8 |
| principal | 24 | 159 | 25 | 29,8 | 47,7 | 32,9 |

Les mêmes patients et partitions sont employés. L’alternative modifie les durées des patients décédés de CPTAC pendant l’entraînement et l’évaluation. Le point de départ des durées reste à confirmer.

## Groupes ELN à 24 mois

| cohorte | groupe | n | À risque | KM (%) | Base commune (%) | Base par étude (%) |
|---|---|---|---|---|---|---|
| BeatAML | Adverse | 46 | 9 | 28,4 | 31,6 | 23,6 |
| BeatAML | Favorable | 54 | 27 | 69,6 | 69,0 | 58,4 |
| BeatAML | Intermediate | 25 | 1 | 12,4 | 48,8 | 34,0 |
| CPTAC | Adverse | 62 | 10 | 37,5 | 37,7 | 26,5 |
| CPTAC | Favorable | 39 | 8 | 29,1 | 62,6 | 46,7 |
| CPTAC | Intermediate | 47 | 4 | 18,7 | 49,3 | 28,9 |

Les résultats par sexe, âge et ELN (y compris les libellés manquants ou ambigus) sont dans calibration.csv. Une ligne est signalée comme fragile avec moins de 20 patients ou moins de 10 encore suivis à l’horizon. Une estimation sans suivi suffisant à l’horizon reste vide sauf si la survie estimée est déjà tombée à zéro.

Dans CPTAC, le modèle stratifié surestime encore la survie à 24 mois du groupe favorable (46,7 % prédits contre 29,1 % observés) et sous-estime celle du groupe adverse (26,5 % contre 37,5 %). Dans BeatAML, pour le groupe favorable, il prédit 58,4 % contre 69,6 % observés. Le groupe intermédiaire de BeatAML ne compte plus qu’un patient à risque à 24 mois. La précision des comparaisons de sous-groupes est donc très inégale.

## Calibration selon la probabilité prédite

![Calibration par tiers de survie prédite](calibration_24_mois.png)

Chaque point regroupe un tiers de la cohorte, défini à partir des prédictions hors entraînement du modèle concerné. Les patients peuvent changer de tiers selon le modèle. Les barres représentent les intervalles de confiance de Kaplan–Meier, conditionnels aux groupes. Elles ne quantifient pas l’incertitude du réentraînement. Un point sous la diagonale correspond à une survie surestimée. Un accord global peut masquer des écarts entre groupes.

Les deux modèles ont des coefficients réestimés. La comparaison décrit les patients de cohortes représentées dans l’entraînement. Les estimations KM supposent une censure indépendante au sein du groupe analysé. Aucun ajustement supplémentaire des prédictions de test n’a été effectué.