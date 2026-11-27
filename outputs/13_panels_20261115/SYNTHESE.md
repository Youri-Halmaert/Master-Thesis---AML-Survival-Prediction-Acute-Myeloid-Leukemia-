# BCL2, CD47 et sélection de deux protéines pour la survie globale
15 novembre 2026

BCL2 et CD47 correspondent au tandem documenté dans le protocole 07. Les deux figurent dans le panel commun de 3 597 gènes. Les analyses comparent des modèles entraînés séparément dans les quatre cohortes, avec les cinq plis de test de l’étape 12. Les 912 patients ont chacun une prédiction hors entraînement par modèle. Les 159 patients CPTAC sont aussi évalués avec la durée alternative.

| C-index Uno à 36 mois, moyenne des cinq plis | Clinique | Clinique + BCL2/CD47 | Clinique + sélection |
|---|---:|---:|---:|
| BeatAML | 0,761 | 0,754 | 0,728 |
| CPTAC | 0,622 | 0,603 | 0,591 |
| CPTAC, durée alternative | 0,651 | 0,644 | 0,660 |
| Allemagne | 0,653 | 0,650 | 0,642 |
| Chine | 0,716 | 0,714 | 0,692 |

Avec la durée principale, la clinique seule obtient le meilleur classement moyen dans chacune des quatre études. Les écarts sont descriptifs. Pour le Brier à 24 mois (plus faible est meilleur), les deux cibles donnent une légère amélioration en Chine (0,189 contre 0,192) et en Allemagne (0,207 contre 0,208).

## Sélection exploratoire

J’ai fixé le nombre de protéines à deux pour comparer des panels de même taille. Dans chaque entraînement, les protéines doivent être observées chez au moins 80 % des patients et variables dans chacune des plateformes présentes. Les médianes et les échelles sont estimées sur l’entraînement, plateforme par plateforme. Un Cox clinique ridge ajuste âge, sexe, ELN et indicatrice d’âge manquant. Pour chaque protéine standardisée, on calcule la valeur absolue de son produit scalaire avec les résidus de martingale cliniques. Les deux plus grands scores déterminent le panel de ce pli. Le modèle final est réajusté sur les mêmes patients. La pénalité ridge est fixée à 10 dans les trois modèles. Cette règle évite un choix de pénalité sur les résultats de test et explique pourquoi la référence clinique peut différer légèrement de l’étape 12.

Dans BeatAML, CA2 et S100B apparaissent chacun dans deux plis sur cinq. Dans CPTAC, BZW2 apparaît dans trois plis avec la durée principale et cinq avec la durée alternative. La date de départ du suivi CPTAC reste à confirmer. Le gain de la sélection dépend de la définition de la durée. Les plis d’entraînement se recouvrent et la fréquence de sélection décrit la stabilité interne.

## Résultats par groupe

Pour clinique + BCL2/CD47, le C-index de Harrell intra-pli est de 0,757, 0,681 et 0,637 dans les groupes ELN favorable, intermédiaire et adverse de BeatAML. Dans CPTAC, il est de 0,643, 0,591 et 0,632. Le fichier sous_groupes.csv détaille les effectifs, décès, paires comparables et C-index par ELN, sexe et âge pour chaque modèle. Les cellules sans paire comparable sont laissées vides. Les petits groupes et la répétition unique limitent la précision.

Les fichiers plis.csv et moyennes.csv contiennent les scores, choix.csv les protéines retenues, predictions.csv les prédictions individuelles et analyse.py le calcul reproductible avec les données locales des étapes 11 et 12. Les résultats évaluent le pronostic de survie globale. L’étude de l’efficacité d’un traitement nécessiterait une analyse distincte.
