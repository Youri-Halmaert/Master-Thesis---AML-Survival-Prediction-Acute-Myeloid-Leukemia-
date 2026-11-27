# Allemagne regroupée : PCA, forêts et SHAP

Analyse exploratoire autorisée le 4 novembre 2026 après consultation des résultats
externes antérieurs. Les 177 patients de découverte et les 75 anciens patients de
validation sont regroupés. Il ne reste aucune validation externe indépendante.
Les résultats de l'étape 04 sont conservés, sans réécriture.

Entrées : 3 823 protéines appariées de l'étape 04, valeurs log2 imputées publiées.
L'imputation initiale sur les cohortes complètes est une limite non corrigée.
Chaque cohorte est centrée/réduite séparément, exclusivement avec ses patients
d'entraînement ; les paramètres sont appliqués aux patients test de cette cohorte.
Une protéine doit varier dans les deux cohortes d'entraînement. Ce traitement ne
garantit pas l'élimination des différences technologiques ou biologiques.

Validation imbriquée 5 x 3, graine 20261104, stratification cohorte x décès x CR1.
Mêmes partitions pour toutes les méthodes. Clinique : âge, sexe, ELN et indicatrice
de cohorte ; mode ELN et standardisation appris sur l'entraînement. Pas de variable
postérieure au diagnostic. Les modèles protéines seules n'ont pas l'indicatrice.

Comparateurs : Kaplan–Meier/prévalence globale ; clinique ; protéines seules et
clinique + protéines pour chacune des trois familles suivantes.

- Référence : Cox Elastic Net (L1=0,5, fractions alpha max 1 ; 0,5 ; 0,2 ; 0,1 ;
  0,05 ; clinique non pénalisée) et logistique L2 (C=0,01 ; 0,1 ; 1).
- PCA apprise sur les protéines d'entraînement, 5 ou 15 composantes, suivie d'un
  Cox ridge (alpha=1 ou 10) ou d'une logistique L2 (C=0,1 ou 1). Les covariables
  cliniques sont ajoutées après PCA. Les composantes ne sont pas blanchies.
- Random Survival Forest / Random Forest classification : 200 arbres,
  max_features=sqrt, min_samples_leaf=5 ou 15, bootstrap, sans pondération de
  classes ; graine fixe. Pas de présélection des protéines sur les issues.

Choix internes : C-index Uno 36 mois maximal en survie, Brier minimal en rémission.
Tous les trois plis doivent réussir ; les avertissements de convergence invalident
un réglage. Égalités : ordre de grille (régularisation forte en premier).
Budget Cox : 200 000 itérations, tolérance 1e-6. Aucun réglage n'est choisi sur
le test externe de la validation croisée. Échec de tous les candidats : arrêt.

Évaluation : Uno 36 mois, Harrell, Brier 12/24 mois ; AUC, précision moyenne,
Brier, log-loss, sensibilité, spécificité et exactitude équilibrée pour CR1
(seuil 0,5). IPCW appris sur l'entraînement et censure administrative à 48 mois
pour les métriques seulement. Scores moyens par pli et scores par cohorte.
Les différences appariées par pli sont descriptives, sans revendication de
significativité sur cinq expériences indépendantes.

Explications uniquement pour les patients hors apprentissage : SHAP interventional
exact pour les modèles linéaires, sur le prédicteur linéaire Cox ou les log-odds
de CR1. Pour PCA + modèle linéaire, la composition linéaire est réexprimée dans
l'espace des protéines, puis SHAP est calculé dans cet espace ; aucune redistribution
heuristique de SHAP de composantes. Référence : moyenne de l'entraînement.

Pour les forêts : approximation Monte Carlo des valeurs de Shapley interventional
par permutations, 32 chemins indépendants et donneurs tirés dans l'entraînement.
Quinze protéines choisies par fréquence de coupure des arbres d'entraînement,
les variables cliniques séparées, et toutes les autres protéines comme un seul
groupe. Les groupes constituent les joueurs du jeu ; leurs valeurs ne sont pas
les SHAP individuelles d'un jeu à 3 823 protéines. Les scores expliqués sont
le risque RSF et la probabilité CR1. Erreur standard Monte Carlo et additivité
rapportées. Les groupes peuvent varier entre plis ; aucune valeur n'est attribuée
individuellement aux protéines du groupe résiduel. Ces explications ne prouvent
ni causalité, ni biomarqueur validé ; les corrélations restent une limite.

Sorties distinctes : outputs/06_allemagne_pool/. Empreintes des données et du code,
audit des partitions, modèles par pli, réglages, prédictions, scores et figures.
Pas de réentraînement final pour un déploiement ou de nouvelle évaluation externe.

Références :
- https://scikit-survival.readthedocs.io/en/stable/user_guide/random-survival-forest.html
- https://scikit-learn.org/stable/common_pitfalls.html
- https://shap.readthedocs.io/en/latest/generated/shap.LinearExplainer.html
