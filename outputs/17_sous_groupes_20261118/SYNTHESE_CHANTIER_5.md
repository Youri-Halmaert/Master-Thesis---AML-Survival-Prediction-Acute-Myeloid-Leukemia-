# Chantier 5 — performances par sous-groupe

18 novembre 2026. Prédictions hors entraînement des 28 sélections du chantier 1. Aucun modèle réentraîné.

224 lignes de survie, 448 lignes aux horizons 12/24 mois, 60 lignes CR1. Les effectifs sont des patients uniques.

## Allemagne — C-index par groupe, modèle Top 1

| Variable | Groupe | N | Décès | C-index | IC95 % conditionnel | Prudence |
|---|---|---:|---:|---:|---|---|
| Tous | Tous | 252 | 98 | 0.677 | 0.625 – 0.732 |  |
| ELN | Adverse | 36 | 22 | 0.641 | 0.491 – 0.782 |  |
| ELN | Favorable | 106 | 29 | 0.733 | 0.658 – 0.809 |  |
| ELN | Intermediate | 109 | 47 | 0.616 | 0.522 – 0.698 |  |
| ELN | Manquant | 1 | 0 | n.e. | n.e. – n.e. | n<20; <5 événements/positifs; C-index non estimable sur toutes les répétitions |
| Âge | <40 | 49 | 9 | 0.745 | 0.583 – 0.895 |  |
| Âge | 40–59 | 111 | 39 | 0.659 | 0.570 – 0.751 |  |
| Âge | ≥60 | 92 | 50 | 0.570 | 0.492 – 0.648 |  |
| Sexe | Femme | 106 | 36 | 0.688 | 0.605 – 0.778 |  |
| Sexe | Homme | 146 | 62 | 0.674 | 0.610 – 0.736 |  |

## Chine — C-index par groupe, modèle Top 1

| Variable | Groupe | N | Décès | C-index | IC95 % conditionnel | Prudence |
|---|---|---:|---:|---:|---|---|
| Tous | Tous | 374 | 131 | 0.706 | 0.654 – 0.755 |  |
| ELN | Adverse | 119 | 66 | 0.690 | 0.624 – 0.756 |  |
| ELN | Favorable | 186 | 37 | 0.657 | 0.549 – 0.763 |  |
| ELN | Intermediate | 69 | 28 | 0.623 | 0.500 – 0.734 |  |
| Âge | <40 | 129 | 26 | 0.611 | 0.480 – 0.721 |  |
| Âge | 40–59 | 150 | 47 | 0.677 | 0.584 – 0.767 |  |
| Âge | ≥60 | 95 | 58 | 0.623 | 0.538 – 0.706 |  |
| Sexe | Femme | 167 | 48 | 0.684 | 0.599 – 0.768 |  |
| Sexe | Homme | 207 | 83 | 0.705 | 0.643 – 0.770 |  |

## BeatAML — C-index par groupe, modèle Top 1

| Variable | Groupe | N | Décès | C-index | IC95 % conditionnel | Prudence |
|---|---|---:|---:|---:|---|---|
| Tous | Tous | 127 | 70 | 0.776 | 0.709 – 0.834 |  |
| ELN | Adverse | 46 | 30 | 0.664 | 0.503 – 0.821 |  |
| ELN | Favorable | 54 | 19 | 0.750 | 0.575 – 0.901 |  |
| ELN | FavorableOrIntermediate | 1 | 0 | n.e. | n.e. – n.e. | n<20; <5 événements/positifs; C-index non estimable sur toutes les répétitions |
| ELN | Intermediate | 25 | 20 | 0.723 | 0.464 – 0.918 |  |
| ELN | IntermediateOrAdverse | 1 | 1 | n.e. | n.e. – n.e. | n<20; <5 événements/positifs; C-index non estimable sur toutes les répétitions |
| Âge | <40 | 27 | 6 | 0.591 | 0.000 – 1.000 |  |
| Âge | 40–59 | 35 | 18 | 0.737 | 0.510 – 0.916 |  |
| Âge | ≥60 | 64 | 45 | 0.675 | 0.563 – 0.789 |  |
| Âge | Manquant | 1 | 1 | n.e. | n.e. – n.e. | n<20; <5 événements/positifs; C-index non estimable sur toutes les répétitions |
| Sexe | Femme | 65 | 31 | 0.817 | 0.692 – 0.904 |  |
| Sexe | Homme | 62 | 39 | 0.736 | 0.636 – 0.825 |  |

## CPTAC — C-index par groupe, modèle Top 1

| Variable | Groupe | N | Décès | C-index | IC95 % conditionnel | Prudence |
|---|---|---:|---:|---:|---|---|
| Tous | Tous | 159 | 104 | 0.644 | 0.585 – 0.700 |  |
| ELN | Adverse | 62 | 37 | 0.648 | 0.539 – 0.749 |  |
| ELN | Favorable | 39 | 26 | 0.704 | 0.526 – 0.863 |  |
| ELN | Intermediate | 47 | 34 | 0.646 | 0.494 – 0.789 |  |
| ELN | Manquant | 11 | 7 | 0.667 | 0.000 – 1.000 | n<20 |
| Âge | <40 | 30 | 10 | 0.500 | 0.200 – 0.768 |  |
| Âge | 40–59 | 44 | 27 | 0.682 | 0.504 – 0.835 |  |
| Âge | ≥60 | 85 | 67 | 0.573 | 0.489 – 0.662 |  |
| Sexe | Femme | 94 | 64 | 0.643 | 0.561 – 0.724 |  |
| Sexe | Homme | 65 | 40 | 0.664 | 0.555 – 0.762 |  |

## Méthode et limites

- **Sélections** : Les 28 lignes du récapitulatif 16 sont conservées : 22 modèles-cohortes de survie et 6 modèles CR1 allemands. Les modèles ne sont pas réentraînés pour les sous-groupes.
- **Cohortes** : Allemagne 252, Chine 374, BeatAML 127, CPTAC 159 patients. Trois répétitions pour Allemagne/Chine, une pour BeatAML/CPTAC. Cinq plis externes à chaque répétition.
- **Groupes** : ELN natifs sans reclassification ; catégories ambiguës et manquantes conservées. Âge <40, 40–59, ≥60 ans ; âge manquant séparé. Sexe renseigné dans les données. Les trois axes sont analysés séparément, sans intersections ELN × âge × sexe.
- **C-index** : Harrell calculé en agrégeant les paires comparables du même pli, puis moyenne des répétitions. Les risques de différents plis ne sont jamais comparés entre eux. Une absence de paire dans une répétition rend la moyenne non estimable.
- **Différence chantier 1** : Le chantier 1 rapporte la moyenne des scores par pli, principalement Uno36. Ici, Harrell intra-pli agrège les paires puis moyenne les répétitions ; les scores globaux peuvent donc différer.
- **IC95 %** : 500 bootstrap de patients au sein de chaque groupe, mêmes poids pour un patient dans toutes les répétitions. Modèles et plis figés, sans réentraînement. Percentiles 2,5/97,5 % si ≥400 tirages estimables. Ces IC sont conditionnels, sans correction des comparaisons multiples.
- **Petits groupes** : Signalement n<20 ou moins de 5 événements/positifs ; pour les classifications, aussi moins de 5 négatifs. Ce sont des repères de prudence, pas des seuils de validité statistique.
- **Horizon de survie** : Utilisation exclusive des probabilités archivées à 12 et 24 mois. Risque de décès = 1 − survie prédite. Seuil descriptif fixé à 0,5, sans optimisation sur les tests. Les horizons 6/18 mois appartiennent au chantier 3.
- **Censure** : Statut connu si décès ≤ horizon ou suivi ≥ horizon. Une censure avant l’horizon est non évaluable, jamais étiquetée survivant. Les non-évaluables sont comptés dans le détail.
- **Biais des scores horizon** : Exactitude/sensibilité/spécificité portent seulement sur les statuts connus. Elles ne sont pas corrigées par IPCW et ne mesurent pas la performance dans toute la population. Un taux élevé peut refléter un déséquilibre de classes.
- **Confusions** : VP/VN = correctement classés ; FP/FN = erreurs. Pour OS, positif = décès à l’horizon. Pour CR1, positif = rémission. N compte les personnes uniques ; les confusions sont moyennées sur les répétitions et peuvent être fractionnaires.
- **Rémission** : CR1 allemande oui/non. Les seuils optimisés dans les plis internes de l’étape 08 sont repris à l’identique. La cible ne mesure pas le délai jusqu’à la rémission.
- **Métriques CR1** : Calcul sur les prédictions hors entraînement de chaque répétition, puis moyenne. AUC et exactitude équilibrée restent non estimables si une classe manque. CSV : Brier, IC95 % conditionnel de l’exactitude et scores par répétition également fournis.
- **Indépendance** : Les répétitions réutilisent les mêmes patients. Ne pas additionner leurs effectifs, ni interpréter leurs confusions comme de nouveaux patients indépendants. Les sous-groupes ne constituent pas une validation externe.
- **Interprétation** : Comparer les résultats avec leurs effectifs et IC. Un C-index différent entre groupes peut refléter une hétérogénéité de risques différente, pas une preuve de discrimination ou de différence intrinsèque de qualité. Aucun test de supériorité de groupe n’est revendiqué.
- **Limites sources** : CPTAC : définition de durée provisoire. Allemagne : découverte et ancienne validation regroupées. Chine : prétraitement de lots fourni globalement. ELN de versions différentes entre études.
- **Rémission autres cohortes** : Chine et CPTAC : cible de rémission absente des tables analysées. BeatAML : aucun modèle CR1 évalué. Ces catégories ne sont pas remplacées par des scores inventés.
- **Vérifications** : Jointures exactes des identifiants, 5 plis par répétition, une prédiction par patient/modèle/répétition, réconciliation des confusions, partitions complètes des groupes. Les C-index BeatAML/CPTAC reproduisent les résultats archivés à 1e-12.
- **Reproduction** : analyse_sous_groupes.py [racine_du_projet], puis build_sous_groupes.mjs. CSV complets et scores_par_repetition.csv conservés. verification.json contient les sources et leurs empreintes SHA-256.
- **Sources cliniques** : Allemagne : feuille Clinical Characteristics de Data S1 et clinique_validation_evaluation.csv. Chine : blood_bld-2024-027692-mmc2.xlsx. BeatAML/CPTAC : tables cliniques préparées de l’étape 11.
- **Sources prédictions** : outputs/08_optimisation/predictions.csv ; outputs/09_chine_modeles/predictions.csv, OS/protocole 08 ; outputs/11_analyse_nouveaux_20261112/results/{BeatAML,CPTAC}/predictions.csv. Sélection : outputs/16_recapitulatif_20261118/recap_data.json.
- **Racine du projet** : C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche