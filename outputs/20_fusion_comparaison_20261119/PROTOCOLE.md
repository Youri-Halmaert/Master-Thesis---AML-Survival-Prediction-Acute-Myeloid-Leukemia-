# Chantier 4 — comparaison appariée séparé / regroupé

18 novembre 2026. Cible : survie globale. CPTAC conserve sa durée provisoire. La rémission temporelle n'est pas disponible sur les quatre cohortes.

## Données et modèles

912 patients, 403 décès, 3 597 symboles de gènes communs : Allemagne 252, Chine 374, BeatAML 127, CPTAC 159. Intersection exacte de l'étape 12, sans correction d'alias. Les deux plateformes allemandes restent distinctes pour la normalisation. Les données fusionnées et partitions sont dans donnees_fusionnees.joblib.

11 variantes : clinique Cox ridge et forêt ; PCA seule et combinée ; clinique + BCL2/CD47 Cox et forêt ; clinique + voies biologiques Cox et forêt ; Elastic Net protéome seul et combiné ; forêt protéome seul. pca_linear et pca_combined historiques désignent ici la même variante combinée. Mito-5 Cox et forêt indisponibles : FAM49B/CYRIB manque dans l'intersection. Aucun remplacement par Mito-4.

Grilles communes : ridge alpha 0,1 / 1 / 10 / 100 ; PCA 5 / 15 composantes et alpha 1 / 10 ; forêt 100 arbres, max_features=sqrt, feuilles 5 / 15 ; Elastic Net l1_ratio=0,5, fractions de pénalité 1 / 0,5 / 0,2 / 0,1. Les familles historiques sont réévaluées avec un protocole harmonisé ; les anciens scores ne sont pas les comparateurs appariés.

Cox ridge : vraisemblance partielle Breslow, pénalité L2 et sommes exponentielles stables. Vérification indépendante des coefficients et probabilités contre scikit-survival. Les modèles regroupés partagent effets et risque de base ; cette hypothèse peut dégrader certaines cohortes.

## Validation

Une validation imbriquée 5 × 3, graine 20261118. Chaque étude est stratifiée par plateforme et décès. Le test regroupé est l'union des tests séparés : mêmes patients, mêmes plis. Chaque patient reçoit une prédiction par modèle et stratégie.

Sélection uniquement dans les trois plis internes : C-index Uno36 moyen, puis moyenne macro des études pour le regroupé. Un candidat doit être valide dans tous les plis/études internes. Aucun réglage sur les horizons de test.

Filtrage (disponibilité ≥80 % et variance non nulle par plateforme), imputation médiane, standardisation et PCA sont appris dans chaque entraînement. Les filtres peuvent retenir des nombres de protéines différents entre stratégies. Les voies sont intersectées avec les protéines admissibles. Clinique : âge, sexe, ELN natifs et indicatrices de données manquantes ; pas d'identifiant de cohorte comme prédicteur.

## Horizons et catégories

Probabilités à 6/12/18/24 mois. Deux découpages dérivés des mêmes courbes :

- 12/24 : ≤12, >12–24, >24 mois ; probabilités 1−S12, S12−S24, S24.
- 6/12/18/24 : ≤6, >6–12, >12–18, >18–24, >24 mois ; différences successives de S(t).

Classe prédite par argmax. Décès ≤24 ou suivi ≥24 : classe observable. Censure avant 24 : classe exacte indéterminée, jamais remplacée par un décès ou une survie prolongée.

## Métriques

Brier IPCW, AUC cumulative/dynamique à chaque horizon, Uno36 et Harrell par étude, puis moyenne macro. Censure estimée sur les patients d'entraînement de l'étude évaluée, pour les deux stratégies. Censure administrative à 48 mois comme auparavant. Moyenne des cinq plis ; couverture incomplète = non estimable.

Sur les classes connues : exactitude, exactitude équilibrée, F1 macro, log-loss et Brier multiclasse (somme des erreurs carrées, 0 à 2). Scores multiclasses non corrigés de la censure. Les matrices et effectifs montrent les classes difficiles. Trois et cinq classes sont des tâches différentes : leur exactitude brute n'est pas une comparaison directe de qualité. Exactitude équilibrée ajustée = (score − 1/K)/(1 − 1/K), repère descriptif seulement.

Écarts regroupé moins séparé : Brier/log-loss négatif favorable ; AUC/Uno/exactitude équilibrée positif favorable. Comparaisons exploratoires, sans test de significativité ni validation externe. Une seule répétition ne mesure pas toute la stabilité. Aucun classement de risques entre patients de cohortes différentes n'est utilisé comme preuve principale.
