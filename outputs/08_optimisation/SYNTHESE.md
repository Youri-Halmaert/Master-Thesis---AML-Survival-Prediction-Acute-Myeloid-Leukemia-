# Optimisation contrôlée des modèles allemands

252 patients, 3 répétitions de validation imbriquée 5 × 3. Toutes les représentations incluent âge, sexe, ELN et origine de cohorte. Les résultats restent exploratoires après plusieurs analyses sur les mêmes données ; aucune validation externe indépendante.

## Résultats moyens

Moyennes des plis puis des répétitions. Les répétitions utilisent les mêmes patients et ne sont pas indépendantes. La rémission est sélectionnée sur le Brier interne ; son seuil est réglé séparément pour l’exactitude équilibrée.

| Modèle | C-index survie ↑ | Brier survie 24 mois ↓ | AUC CR1 ↑ | Brier CR1 ↓ | Exactitude équilibrée CR1 ↑ |
|---|---:|---:|---:|---:|---:|
| Clinique · contrôle précédent | 0.656 | 0.205 | 0.757 | 0.149 | 0.571 |
| Clinique · linéaire optimisé | 0.652 | 0.206 | 0.757 | 0.149 | 0.707 |
| Clinique · forêt optimisée | 0.651 | 0.214 | 0.756 | 0.152 | 0.706 |
| Target proteins Mito-5 · linéaire | 0.656 | 0.207 | 0.755 | 0.148 | 0.702 |
| Target proteins Mito-5 · forêt | 0.660 | 0.211 | 0.709 | 0.159 | 0.638 |
| Target proteins BCL2/CD47 · linéaire | 0.659 | 0.204 | 0.746 | 0.151 | 0.702 |
| Target proteins BCL2/CD47 · forêt | 0.665 | 0.205 | 0.728 | 0.153 | 0.679 |
| Scores de voies · linéaire | 0.660 | 0.206 | 0.744 | 0.151 | 0.678 |
| Scores de voies · forêt | 0.661 | 0.210 | 0.689 | 0.161 | 0.673 |
| PCA · linéaire | 0.671 | 0.209 | 0.747 | 0.153 | 0.693 |
| PCA · forêt | 0.636 | 0.215 | 0.699 | 0.161 | 0.672 |
| Inner-selected strategy | 0.640 | 0.221 | 0.741 | 0.155 | 0.698 |

![Comparaison](figures/comparaison.png)

## Lecture des résultats

- Survie : meilleure moyenne descriptive **PCA · linéaire**, uno_cindex_36=0.671 ; contrôle précédent=0.656. La stratégie choisissant aussi le modèle dans les plis internes obtient 0.640.
- Rémission : meilleure moyenne descriptive **Target proteins Mito-5 · linéaire**, brier=0.148 ; contrôle précédent=0.149. La stratégie choisissant aussi le modèle dans les plis internes obtient 0.155.
- PCA + Cox améliore le classement des risques (C-index 0.671 contre 0.656), mais son Brier à 24 mois est moins bon (0.209 contre 0.205). Ce n’est donc pas une amélioration globale des prédictions de survie.
- BCL2/CD47 + forêt améliore la forêt clinique seule : C-index 0.665 contre 0.651 ; Brier à 24 mois 0.205 contre 0.214. L’amplitude reste modeste et nécessite une confirmation indépendante.
- Pour la même logistique clinique optimisée, passer de 0,5 au seuil interne augmente l’exactitude équilibrée de 0.574 à 0.707. La spécificité pour les non-rémissions passe de 0.205 à 0.620, au prix d’une sensibilité pour les rémissions passant de 0.944 à 0.793. Les probabilités et l’AUC sont inchangées.
- La pondération balanced a été retenue dans 0 des 165 choix CR1 enregistrés (contrôle inclus). Cela décrit la sélection au Brier sur cette grille, sans conclure que la pondération serait toujours inutile.
- La sélection automatique de la famille/représentation reste instable et ne dépasse pas le contrôle clinique sur les scores moyens de classement et de probabilités. Multiplier les essais ne garantit pas une meilleure généralisation.

Le meilleur modèle observé après comparaison n’est pas automatiquement un modèle validé. Consulter les différences appariées contre la clinique de même famille et leur variation entre répétitions.

## Seuil de rémission

Les probabilités sont choisies selon le Brier interne. Le seuil est ensuite déterminé à partir des prédictions hors apprentissage des trois plis internes. Aucun patient test externe ne participe au réglage. L’AUC et le Brier ne changent pas lorsqu’on change uniquement le seuil. Le contrôle clinique historique reste à 0,5.

![Seuils](figures/seuils_cr1.png)

## Ce qui a été testé

- Cox ridge/logistique avec les mêmes grilles de pénalisation pour clinique et représentations enrichies.
- Forêts cliniques seules et enrichies, avec réglage de la profondeur, taille des feuilles et max_features. 100 arbres dans tous ces essais, contre 200 dans les étapes antérieures ; les comparaisons de famille utilisent les contrôles réentraînés ici.
- Pondération de classes balanced ou absence de pondération pour tous les nouveaux classifieurs CR1.
- PCA à 2,5,10,15,25 composantes ; axes standardisés dans l’entraînement. La grille PCA + forêt est une recherche conjointe limitée, documentée dans le protocole.
- Target proteins : panel Mito-5 et BCL2/CD47, conservés séparément.
- Trois scores de moyenne des protéines standardisées de voies Reactome prédéfinies : transport respiratoire d’électrons, apoptose, reformation du pore nucléaire. Ce sont des résumés d’abondance, pas des mesures directes d’activité de voie.

## Contrôles et limites

- 0 échecs numériques internes documentés ; candidats retenus valides dans les trois plis internes.
- Première répétition identique aux partitions de 06 ; toutes les autres méthodes sont évaluées sur les mêmes patients par pli.
- Reproduction du contrôle clinique de 06 vérifiée : écart numérique maximal 0.00e+00.
- Prétraitement, PCA, scores, paramètres et seuils appris sans les patients externes des plis.
- La sélection des panels de l’article sur ces mêmes cohortes et l’imputation publiée sur les cohortes complètes restent des limites.
- Les cohortes diffèrent par leur technologie et fréquence de CR1 ; seulement cinq non-rémissions dans l’ancienne validation. Les résultats par cohorte sont exportés et peuvent être instables.
- Les essais répétés après consultation des scores précédents ne remplacent pas une nouvelle cohorte de validation. Aucun intervalle de confiance n’est calculé en traitant les quinze plis comme indépendants.

## Fichiers

- `comparaison_modeles.csv`, `scores_par_repetition.csv`, `differences_appariees.csv` : performances et stabilité.
- `predictions.csv`, `calibration_descriptive.csv` : prédictions hors entraînement et calibration.
- `choices.csv`, `selection_strategie.csv`, `poids_classes_retenus.csv` : modèles, paramètres et seuils.
- `threshold_training.csv` : probabilités internes utilisées pour choisir les seuils, avec identifiants.
- `pathway_membership.csv` : listes Reactome et couverture protéomique.
- `audit_partitions.json`, `verification.json`, `manifest.json`, `tuning.csv`, `failures.csv` : audit et contrôles.
- `repeat_*_fold_*.joblib` : modèles de chaque pli et prétraitements. Aucun modèle final de déploiement.
