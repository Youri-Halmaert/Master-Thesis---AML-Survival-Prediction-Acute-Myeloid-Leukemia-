# Panel commun et modèles multicoho rte — 12 novembre 2026

Protocole figé avant les scores de cette étape. Les résultats Allemagne/Chine historiques et l'analyse prioritaire BeatAML/CPTAC restent conservés.

## Panel et populations

3 597 symboles de gènes exacts, uniques et non ambigus, présents dans Allemagne, Chine, BeatAML et CPTAC. Le panel allemand est celui déjà validé par symbole unique ET accession UniProt commune entre découverte et validation (3 823 candidats). L'intersection exige donc cinq matrices protéomiques sources, regroupées en quatre ensembles d'étude. Les groupes chinois à plusieurs gènes et les symboles dupliqués sont exclus. Aucun alias n'est corrigé automatiquement ; ce panel conservateur n'assure pas une identité des isoformes ou des peptides mesurés. Aucune issue n'intervient dans l'intersection. L'existence de ce panel dans les études cibles est connue : il s'agit d'un schéma commun prédéfini, pas d'une recherche de protéines sur les issues de test.

Allemagne 252 patients/98 décès, Chine 374/131, BeatAML 127/70, CPTAC 159/104. Identifiants préfixés par étude. Populations inchangées par rapport aux analyses sources. La cible CPTAC reste PROVISOIRE (Days to last contact or death + Status) ; l'analyse de sensibilité de l'étape précédente a montré que la comparaison clinique/protéines dépend du codage. L'incertitude se transmet à cette étape.

Les libellés ELN natifs sont conservés (Allemagne découverte/Chine/BeatAML 2017, validation allemande année non confirmée, CPTAC référence 2022). Leur utilisation comme covariable commune est une approximation exploratoire, pas une reclassification harmonisée. Les populations comprennent des âges, traitements et sous-types différents.

## Modèles et préparation

Quatre modèles : Kaplan–Meier, Cox clinique ridge, PCA + Cox protéines, PCA + Cox combiné. Réutilisation des grilles de la phase prioritaire : alpha clinique 10/1/0,1 ; PCA 5/15 composantes et alpha 10/1. Les forêts et Cox elastic net ne sont pas relancés dans cette première comparaison du panel commun.

Cinq plateformes de normalisation : Allemagne découverte, Allemagne validation, Chine, BeatAML, CPTAC. Dans CHAQUE entraînement : disponibilité >=80 % et variance non nulle dans chaque plateforme présente, médiane par plateforme pour imputation, z-score par plateforme appris sur ses seuls patients d'entraînement. PCA ensuite apprise sur l'ensemble d'entraînement normalisé. Clinique : âge médian d'entraînement, sexe, ELN intermédiaire/adverse/inconnu, indicatrice d'âge manquant, z-score clinique global d'entraînement. Aucun identifiant de cohorte n'est utilisé comme prédicteur. Le Cox suppose des effets et un risque de base communs, hypothèse forte dont les performances par cohorte doivent montrer les limites.

## Expériences

1. Modèles séparés dans chacune des quatre cohortes sur le même panel commun : validation imbriquée 5 × 3.
2. Modèle regroupé : validation imbriquée 5 × 3 avec répartition par plateforme × événement ; chaque entraînement contient les quatre études et chaque patient est testé une fois. Cette expérience évalue de nouveaux patients dans des cohortes connues.
3. Transfert trois études vers la quatrième, répété quatre fois. Tous les modèles et hyperparamètres sont appris sur les trois études sources. Pour la plateforme absente de l'entraînement, imputation et z-score estimés sur les protéomes cibles sans consulter leurs issues : **adaptation transductive explicitement déclarée**, analogue à la règle historique d'adaptation allemande. Ce résultat ne décrit pas une prédiction prospective d'un patient isolé. Le choix des protéines variables/observées et la PCA restent déterminés sur les études sources.

Graine 20261112. Pour 1 et 2, les partitions sont stratifiées plateforme × événement. Les partitions séparées et regroupées ne sont pas identiques : leurs écarts sont descriptifs, pas une différence appariée à splits identiques. Sélection interne par moyenne non pondérée des C-index Uno à 36 mois dans les études de validation interne. Trois plis internes valides et toutes les études présentes requis. Égalités résolues par ordre de grille. Une étude avec une métrique interne non estimable invalide ce candidat pour le pli.

## Évaluation et limites

Expériences 1/2 : Harrell, Uno36, Brier12/24, avec IPCW appris sur les patients d'entraînement de la même étude. Censure administrative à 48 mois pour Uno/Brier, durées complètes pour Harrell. Résultats par cohorte puis moyenne macro ; ne pas utiliser le classement de patients de différentes études comme preuve principale de généralisation.

Expérience 3 : C-index Harrell uniquement. Pas de revendication de calibration de survie dans une étude nouvelle ; pas d'Uno/Brier fondés sur un transport non vérifié de la distribution de censure des études sources. Le risque de base commun estimé sur les études sources n'est pas recalibré avec les issues cibles. Les issues cibles ne sont lues pour les scores qu'après les choix de modèles et les transformations des protéomes cibles.

Les scores par ELN/sexe/âge dans les expériences 1/2 seront calculés à partir des seules paires d'un même pli, comme précédemment. Les petits effectifs seront signalés ; pas de réentraînement de modèles dédiés à chaque groupe. Les comparaisons séparé/regroupé/transfert et avec l'étape précédente sont exploratoires (une répétition, populations et procédures en partie différentes). Aucune sélection des méthodes a posteriori selon le score cible.
