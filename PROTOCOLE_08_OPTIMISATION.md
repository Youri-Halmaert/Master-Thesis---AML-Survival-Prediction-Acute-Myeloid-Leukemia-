# Optimisation contrôlée : Allemagne regroupée

Plan fixé le 5 novembre 2026 avant les scores de cette étape. Extension
exploratoire après consultation des étapes 06/07, sur les mêmes 252 patients ;
pas de validation externe indépendante ni de garantie de gain.

Validation imbriquée répétée : 3 répétitions × 5 plis externes × 3 internes,
stratification cohorte × décès × CR1. Graines externes 20261104, 20262104,
20263104 ; graines internes = graine externe + pli. La première répétition
reproduit exactement les partitions de l'étape 06. Toutes les méthodes partagent
les partitions de chaque répétition. Les plis/répétitions ne sont pas indépendants.

Entrées conservées : 3 823 protéines appariées imputées publiées. Centrage/réduction
par cohorte sur les seuls patients d'entraînement. Âge, sexe, ELN et indicatrice
de cohorte inclus dans tous les modèles. Mode ELN appris sur l'entraînement.
Toutes les transformations suivantes sont réapprises dans chaque pli interne.

Représentations comparées pour deux familles (Cox ridge/logistique L2 et forêts) :
- Clinique seule (références adaptées à chaque famille).
- Clinique + Target proteins Mito-5 : FAM49B/CYRIB, CSK, NUP88, TPR, MRPL19.
- Clinique + Target proteins BCL2/CD47.
- Clinique + trois scores de voies Reactome fixées : R-HSA-611105 (Respiratory
  electron transport), R-HSA-109581 (Apoptosis), R-HSA-9615933 (Postmitotic nuclear
  pore complex reformation). Un score est la moyenne non pondérée des protéines
  standardisées disponibles de la voie ; ce n'est pas une mesure d'activité de
  voie, notamment pour l'apoptose qui comporte des régulateurs opposés. Les listes
  viennent de l'archive locale Reactome préexistante et sont exportées/empreintées.
  Les scores sont ensuite standardisés sur l'entraînement.
- Clinique + PCA de toutes les protéines, 2, 5, 10, 15 ou 25 composantes. PCA
  randomisée à graine fixe, calcul de 25 axes puis préfixe retenu. Les composantes
  sont standardisées sur l'entraînement pour rendre la pénalisation comparable
  à celle des covariables cliniques. Ce changement est explicite par rapport à 06.

Contrôle historique supplémentaire : Cox clinique alpha=1e-4 ; logistique
clinique C dans 0,01 ; 0,1 ; 1, sans pondération, selon le protocole de 06.
Ce contrôle est réentraîné sur les partitions de chaque répétition.

Réglages fixés :
- Cox ridge alpha dans 0,01 ; 0,1 ; 1 ; 10 ; 100 (grille ordonnée forte à faible).
  Toutes les covariables sont pénalisées, de façon identique dans chaque représentation.
- Logistique C dans 0,001 ; 0,01 ; 0,1 ; 1 ; 10, avec et sans class_weight=balanced.
- Forêts de 100 arbres pour réglage et évaluation, graine fixe, sans ajustement
  a posteriori du nombre d'arbres. Huit configurations structurelles fixées :
  (feuille, profondeur, max_features) = (3,None,sqrt), (5,None,sqrt),
  (15,None,sqrt), (3,3,1.0), (5,3,1.0), (15,3,1.0), (5,None,1.0), (15,None,1.0).
  Pour CR1, chaque configuration est testée avec/sans pondération balanced.
  Pour PCA + forêt, recherche conjointe limitée : ces huit configurations sont
  associées respectivement à 2,5,10,15,25,5,10,15 composantes (16 candidats CR1).
  Ce n'est pas la grille cartésienne exhaustive.

Sélection interne sur moyenne Uno à 36 mois maximale (survie) ou Brier minimal
(CR1), trois plis réussis obligatoires ; égalité départagée par ordre de grille.
Avertissements numériques/convergence : candidat invalidé et échec documenté.
Chaque configuration retenue est réentraînée sur l'ensemble de l'entraînement externe.

CR1 : conservation des prédictions de probabilités hors apprentissage des plis
internes pour le réglage retenu. Le seuil maximisant l'exactitude équilibrée est
choisi sur ces prédictions (grille 0,05 à 0,95 par 0,025 ; égalité : plus proche de
0,5, puis plus petit). Il est figé avant prédiction externe. Le contrôle clinique
historique garde 0,5. Tous les autres modèles rapportent aussi les métriques au
seuil 0,5. AUC/Brier/log-loss sont indépendants du seuil. Aucun suréchantillonnage,
aucun ajustement sur le test externe et aucune promesse d'amélioration de calibration.

Une ligne « Inner-selected strategy » choisit aussi la famille/représentation
dans les seuls plis internes, parmi les dix nouveaux modèles, puis reprend les
prédictions externes du modèle retenu. Les classements des dix modèles après
observation des résultats restent descriptifs et ne sont pas une validation
indépendante du meilleur modèle observé.

Évaluation : mêmes Uno 36, Harrell, Brier 12/24, AUC, précision moyenne, Brier,
log-loss, sensibilité, spécificité, exactitude équilibrée que précédemment ;
métriques par cohorte en plus du regroupement, IPCW appris sur l'entraînement,
censure administrative métrique à 48 mois. Moyennes des plis par répétition,
différences appariées contre contrôle historique et référence clinique de même
famille. Pas d'IC naïf traitant les 15 plis comme indépendants. Calibration
descriptive par tertiles de probabilités hors entraînement, par répétition.

Limites conservées : imputation publiée sur cohortes complètes, technologies
différentes, sélection des panels publiée sur ces mêmes patients, 5 non-rémissions
seulement dans l'ancienne validation. Les résultats mesurent une validation interne
après plusieurs explorations. Les tests de 06/07 restent inchangés.

Sorties dans outputs/08_optimisation/ ; checkpoints par répétition/pli,
empreintes des sources, du protocole, des grilles et du code, paramètres,
seuils, prédictions, échecs et audit complet. Pas de modèle final de déploiement.
