# Allemagne regroupée : PCA, forêts et SHAP

252 patients (177 découverte + 75 ancienne validation), 3 823 protéines appariées. Analyse exploratoire après consultation des résultats précédents : aucune validation externe indépendante.

Validation imbriquée 5 × 3, mêmes patients test pour toutes les méthodes. Normalisation par cohorte apprise exclusivement sur l’entraînement ; âge, sexe, ELN et origine de cohorte dans les modèles cliniques/combinés.

## Performances internes

Moyennes non pondérées des cinq plis ; les scores ne sont pas directement comparables à ceux des anciens 177 patients. Plus haut est meilleur pour C-index/AUC ; plus bas est meilleur pour Brier.

| Modèle | C-index Uno survie | Brier survie 24 mois | AUC CR1 | Brier CR1 |
|---|---:|---:|---:|---:|
| Sans prédicteurs | 0.500 | 0.225 | 0.500 | 0.175 |
| Clinique + cohorte | 0.658 | 0.202 | 0.760 | 0.149 |
| Linéaire · protéines | 0.580 | 0.252 | 0.559 | 0.187 |
| Linéaire · combiné | 0.662 | 0.233 | 0.586 | 0.183 |
| PCA · protéines | 0.618 | 0.216 | 0.498 | 0.180 |
| PCA · combiné | 0.683 | 0.196 | 0.734 | 0.154 |
| Forêt · protéines | 0.616 | 0.214 | 0.578 | 0.173 |
| Forêt · combiné | 0.630 | 0.212 | 0.572 | 0.175 |

![Comparaison](figures/comparaison.png)

## Lecture des résultats

14 réglages internes ont échoué numériquement et ont été exclus. Chaque réglage retenu a réussi les trois plis internes correspondants. Les échecs sont détaillés dans `failures.csv`.
- Survie : meilleure moyenne observée pour **PCA · combiné** (uno_cindex_36=0.683). Ce classement descriptif sur ces plis ne démontre pas une supériorité reproductible.
- Rémission : meilleure moyenne observée pour **Clinique + cohorte** (brier=0.149). Ce classement descriptif sur ces plis ne démontre pas une supériorité reproductible.
- PCA + clinique : différence moyenne de C-index contre clinique +0.025. Le Cox PCA pénalise également les coefficients cliniques ; cet écart ne peut donc pas être attribué uniquement à l’ajout des protéines.
- Forêt · protéines en rémission, seuil fixé à 0,5 : sensibilité 1.000, spécificité 0.000. Ces valeurs doivent accompagner l’AUC : le déséquilibre des classes peut conduire à prédire la rémission pour presque tous les patients. Aucun seuil n’est ajusté sur les tests.
- Forêt · combiné en rémission, seuil fixé à 0,5 : sensibilité 0.995, spécificité 0.000. Ces valeurs doivent accompagner l’AUC : le déséquilibre des classes peut conduire à prédire la rémission pour presque tous les patients. Aucun seuil n’est ajusté sur les tests.

## Explications SHAP

Les modèles linéaires, y compris PCA + Cox/logistique, sont expliqués exactement dans l’espace original des prédicteurs standardisés. Pour PCA, la composition linéaire est réexprimée en coefficients protéiques. Un SHAP positif augmente le prédicteur Cox (risque) ou les log-odds de rémission, selon la tâche.

Les forêts utilisent un jeu de Shapley par groupes : 15 protéines repérées dans les arbres d’entraînement, chaque variable clinique séparément et un bloc OTHER_PROTEINS_GROUP. 32 permutations/donneurs donnent une approximation avec erreur standard Monte Carlo. Le bloc résiduel ne peut pas être interprété comme une protéine ; ses membres et les 15 protéines peuvent changer d’un pli à l’autre. Le résumé indique le nombre de plis et de patients concernés. Les amplitudes ne se comparent pas entre échelles de modèles.

Erreur maximale d’additivité : 1.42e-14. L’additivité vérifie la reconstruction du score, pas la précision de chaque attribution Monte Carlo.

## Limites

- Les profils CR1 diffèrent fortement : découverte 125/177 ; ancienne validation 70/75. Les scores par cohorte sont indispensables ; la spécificité de CR1 sur l’ancienne validation est très incertaine avec seulement cinq non-rémissions.
- Une normalisation par cohorte ne garantit pas l’harmonisation de deux technologies. Le modèle dépend de la cohorte connue ; sa généralisation à une troisième cohorte reste à tester.
- Imputation publiée sur les cohortes entières et définition/version ELN externe conservées comme limites.
- Petit effectif, nombreux prédicteurs ; plis d’entraînement recouvrants ; pas de test de significativité naïf sur cinq plis.
- SHAP décrit les modèles, sans causalité ni preuve de biomarqueur ; les protéines corrélées limitent l’interprétation.

## Fichiers

- `comparaison_modeles.csv` : scores globaux et séparés par cohorte.
- `differences_appariees.csv` : différences sur les mêmes plis contre la référence clinique.
- `calibration_descriptive.csv` : probabilités hors entraînement par tertiles et observations (Kaplan–Meier pour la survie).
- `predictions.csv`, `audit_partitions.json`, `verification.json` : prédictions et contrôles.
- `choices.csv`, `tuning.csv`, `failures.csv` : réglages et éventuels échecs numériques.
- `pca_variance.csv` : nombre de composantes retenues et variance expliquée sur l’entraînement.
- `shap_resume.csv`, `shap_checks.csv`, `shap_*.npz`, `local_*.csv` : explications globales et locales.
- `fold_*.joblib` : prétraitement et modèles des cinq plis ; aucun modèle final de déploiement.
