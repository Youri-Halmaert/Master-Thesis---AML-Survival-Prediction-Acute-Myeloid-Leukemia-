# Modèles de survie dans la cohorte chinoise

374 patients, 10 016 groupes de protéines. OS et EFS analysées séparément. La rémission CR1 est absente : aucun score AUC/Brier CR1, seuil, sensibilité ou spécificité CR1 ne peut être calculé.

52/52 lignes modèle–critère complètes. 37400 prédictions hors entraînement. Moyennes des partitions, puis des répétitions. Les résultats sont une validation interne chinoise, pas un transfert des modèles allemands.

## OS : analyse optimisée

| Modèle | Uno 36 mois | Harrell | Brier 12 mois | Brier 24 mois |
|---|---:|---:|---:|---:|
| Clinique / protocole précédent | 0.724 | 0.706 | 0.171 | 0.190 |
| Clinique / linéaire | 0.723 | 0.707 | 0.171 | 0.191 |
| Clinique / random forest | 0.702 | 0.689 | 0.176 | 0.201 |
| Clinique + Mito (5) / linéaire | 0.722 | 0.706 | 0.171 | 0.193 |
| Clinique + Mito (5) / random forest | 0.698 | 0.684 | 0.176 | 0.200 |
| Clinique + BCL2/CD47 / linéaire | 0.725 | 0.706 | 0.170 | 0.189 |
| Clinique + BCL2/CD47 / random forest | 0.702 | 0.696 | 0.171 | 0.197 |
| Clinique + voies biologiques / linéaire | 0.720 | 0.700 | 0.174 | 0.191 |
| Clinique + voies biologiques / random forest | 0.682 | 0.671 | 0.177 | 0.204 |
| Clinique + PCA du protéome / linéaire | 0.720 | 0.702 | 0.172 | 0.192 |
| Clinique + PCA du protéome / random forest | 0.682 | 0.676 | 0.179 | 0.211 |
| Sélection du modèle en validation interne | 0.712 | 0.694 | 0.173 | 0.195 |

Meilleure concordance descriptive : Clinique + BCL2/CD47 / linéaire (Uno 0.725, contrôle clinique 0.724). Ce classement après observation ne constitue pas une validation indépendante du meilleur modèle.

## EFS : analyse optimisée

| Modèle | Uno 36 mois | Harrell | Brier 12 mois | Brier 24 mois |
|---|---:|---:|---:|---:|
| Clinique / protocole précédent | 0.686 | 0.676 | 0.204 | 0.212 |
| Clinique / linéaire | 0.686 | 0.676 | 0.205 | 0.212 |
| Clinique / random forest | 0.679 | 0.669 | 0.210 | 0.221 |
| Clinique + Mito (5) / linéaire | 0.690 | 0.684 | 0.203 | 0.212 |
| Clinique + Mito (5) / random forest | 0.671 | 0.660 | 0.211 | 0.222 |
| Clinique + BCL2/CD47 / linéaire | 0.694 | 0.685 | 0.200 | 0.204 |
| Clinique + BCL2/CD47 / random forest | 0.683 | 0.675 | 0.201 | 0.212 |
| Clinique + voies biologiques / linéaire | 0.684 | 0.674 | 0.207 | 0.209 |
| Clinique + voies biologiques / random forest | 0.672 | 0.659 | 0.212 | 0.216 |
| Clinique + PCA du protéome / linéaire | 0.676 | 0.664 | 0.209 | 0.211 |
| Clinique + PCA du protéome / random forest | 0.662 | 0.649 | 0.217 | 0.222 |
| Sélection du modèle en validation interne | 0.675 | 0.668 | 0.209 | 0.215 |

Meilleure concordance descriptive : Clinique + BCL2/CD47 / linéaire (Uno 0.694, contrôle clinique 0.686). Ce classement après observation ne constitue pas une validation indépendante du meilleur modèle.

## Interprétation et limites

- Comparer les modèles au sein du même critère et protocole. La calibration et la concordance sont distinctes.
- EFS ne remplace pas la rémission CR1. Les sous-groupes allemands exploration/validation ne sont pas créés artificiellement.
- Les sept protéines cibles sont présentes. Les scores de voies sont des scores d’abondance, pas d’activité.
- Les données chinoises ont été corrigées des lots en amont sur la cohorte entière. Ce traitement ne peut être réestimé à l’intérieur des plis.
- Pas de validation externe indépendante. Cohortes, populations et nombres de protéines différents entre pays.
- Les échecs numériques sont consignés. Aucun candidat non convergé n’est retenu.

## Fichiers

comparaison_modeles.csv : 52 lignes. metrics.csv : partitions. predictions.csv : prédictions hors entraînement. differences_appariees.csv : écarts entre modèles optimisés et contrôles. shap_summary.csv : explications 06/07. calibration_descriptive.csv : tertiles par répétition. PROTOCOLE_09_CHINE_MODELES.md : plan et adaptations.
