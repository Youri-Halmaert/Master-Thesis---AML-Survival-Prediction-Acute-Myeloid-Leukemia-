# Target proteins : clinique + panels cités dans l'article

Extension exploratoire définie le 4 novembre 2026. Même population allemande
regroupée (252 patients), mêmes partitions externes et internes que l'étape 06.
Survie globale et rémission CR1. Aucune validation externe indépendante.

Catégorie : **Target proteins**. Deux panels fixés avant les nouveaux scores :

- **Mito panel — 5 proteins** : CYRIB, CSK, NUP88, TPR, MRPL19. Ce sont les cinq
  marqueurs explicitement représentés dans la figure 4D du PDF local (page PDF 10,
  page imprimée 309). Ils expliquent la classification C-Mito dans l'article.
  Ce panel réduit n'est pas la signature complète : les méthodes décrivent 31
  protéines sélectionnées, 28 mesurées dans la validation et 27 contributives.
  CYRIB correspond à FAM49B dans les fichiers, accession commune Q9NUQ9.
- **Therapeutic targets — BCL2/CD47** : BCL2 (cible de venetoclax citée dans le
  résumé et l'introduction) et CD47 (cible thérapeutique discutée dans les résultats).
  Le complexe respiratoire I est également ciblé dans l'article, mais ne désigne
  pas une protéine unique : aucune liste arbitraire de sous-unités n'est ajoutée.

Le nom Target proteins est une catégorie analytique demandée par l'utilisateur :
les cinq marqueurs Mito ne sont pas présentés comme cinq cibles thérapeutiques.
Les panels ont été choisis à partir de l'article, sans comparaison de leurs scores.
L'article a cependant sélectionné/étudié ces protéines sur les mêmes cohortes :
la validation interne actuelle ne supprime pas ce biais de sélection antérieur.

Tous les modèles incluent âge, sexe, ELN et indicatrice de cohorte. Normalisation
par cohorte apprise sur l'entraînement, mode ELN sur l'entraînement. Les anciens
modèles et leurs scores restent figés et sont réutilisés comme comparateurs
uniquement après vérification des patients et partitions.

Trois familles par panel et par tâche :
- Linéaire : Cox Elastic Net (L1=0,5, fractions 1 ; 0,5 ; 0,2 ; 0,1 ; 0,05,
  covariables cliniques non pénalisées), ou logistique L2 (C=0,01 ; 0,1 ; 1).
- PCA sur les protéines du panel seulement, puis Cox ridge (alpha=10 ou 1)
  ou logistique (C=0,1 ou 1). Composantes : 1, 2, 3 ou 5 pour le panel Mito ;
  1 ou 2 pour BCL2/CD47. Une PCA conservant toutes les composantes est une
  rotation sans réduction de dimension. Si une protéine est constante dans
  un entraînement, les configurations PCA trop grandes sont invalidées.
- Random Survival Forest / Random Forest classifier : 200 arbres, max_features
  sqrt, min_samples_leaf 15 ou 5 ; mêmes paramètres que l'étape 06.

Choix sur 3 plis internes : Uno 36 mois maximal ou Brier CR1 minimal ; tous les
plis doivent réussir. Égalités : ordre de grille. Échec numérique : documenter
et exclure le candidat, sans choix sur le test externe. Pas d'adaptation du seuil
CR1 (0,5), ni de pondération des classes ajoutée après observation des scores.

Métriques identiques à l'étape 06, globales et par cohorte. Moyennes par pli et
différences appariées descriptives. Le Cox PCA pénalise aussi la clinique : son
écart avec le Cox clinique ne mesure pas strictement l'effet des protéines.

SHAP hors apprentissage : calcul linéaire interventional exact (Cox sur prédicteur
linéaire, logistique sur log-odds), composition PCA réexprimée sur les protéines.
Forêts : approximation interventional par 32 permutations et donneurs
d'entraînement. Comme il n'y a que 2 ou 5 protéines, chaque variable clinique et
chaque protéine est un joueur individuel ; aucun groupe résiduel non vide.
Erreurs standard Monte Carlo et reconstruction additive sont enregistrées.

Sources : PDF local The proteogenomic subtypes of acute myleoid leukemia -main.pdf,
figure 4D, résumé, discussion CD47 et STAR Methods ;
https://www.ncbi.nlm.nih.gov/gene/51571 (CYRIB/FAM49B).

Sorties : outputs/07_target_proteins/. Notebook : 07_target_proteins.ipynb.
