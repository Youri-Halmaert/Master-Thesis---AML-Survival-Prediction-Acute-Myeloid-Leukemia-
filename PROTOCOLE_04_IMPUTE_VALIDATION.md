# Analyse allemande sur protéome imputé : survie et rémission

Protocole défini le 31 octobre 2026, avant calcul des performances sur les 75 patients de validation. Les descriptions des cohortes et certains résultats publiés étaient déjà connus : il ne s'agit pas d'une étude prospective ni d'un jeu de données jamais consulté.

## Population et entrées

Développement sur les 177 patients de découverte, y compris F11, F86 et F132. Les exclusions provisoires du protocole antérieur ne sont pas appliquées à cet export imputé. La source de travail est la feuille `Proteome impute log2` du nouveau classeur ; les z-scores descriptifs globaux ne sont pas utilisés comme entrée de validation croisée. L'imputation publiée, déjà réalisée sur les cohortes entières, est une limite irréductible de cette analyse.

Les variables cliniques au diagnostic sont l'âge, le sexe et ELN. Le sexe est codé m=1, f=0 ; ELN utilise deux indicatrices avec Favorable comme référence. L'âge et les indicatrices sont standardisés sur l'apprentissage. Une éventuelle valeur ELN manquante est remplacée par le mode de l'apprentissage. La version du champ ELN de validation reste une limite documentaire. Les traitements reçus, la greffe, la clairance à J15 et CR1 ne sont jamais utilisés comme prédicteurs au diagnostic.

Les protéines sont restreintes à un symbole de gène unique, non ambigu et non dupliqué dans chacune des deux matrices, avec au moins une accession UniProt canonique commune. Le suffixe d'isoforme est ignoré pour l'appariement. Cette règle est conservatrice mais n'établit pas l'identité parfaite des groupes protéiques. La liste dépend de la disponibilité des protéines dans la cohorte cible, sans utiliser ses issues. Elle est identique pour les comparaisons internes et externes.

## Deux tâches distinctes

1. Survie globale : OS en mois et Death Event. Les métriques sont le C-index de Uno limité à 36 mois, le C-index de Harrell descriptif et les scores de Brier à 12 et 24 mois. Les métriques IPCW utilisent la distribution de censure de l'apprentissage ; une censure administrative à 48 mois évite de comparer les queues de suivi incompatibles. Les modèles utilisent les durées originales. Un patient censuré avant un horizon n'est jamais transformé en décès ou en survivant certain.
2. Rémission : CR1=1 et no CR1=0, sans exclusion des décès précoces. L'article définit la première rémission à 45 jours après le dernier cycle d'induction, avec possibilité de cytopénies résiduelles. La cible est le statut enregistré, pas la rémission à un horizon fixe depuis le diagnostic ni une mesure de durée sans rechute. Les métriques sont AUC, précision moyenne, Brier, log-loss, sensibilité, spécificité et exactitude équilibrée. Seuil de classification fixé à 0,5.

## Modèles et validation interne

Quatre comparateurs pour chaque tâche : référence sans prédicteurs (Kaplan-Meier ou prévalence CR1), clinique, protéines seules, combiné clinique + protéines.

- Survie : Cox clinique avec ridge fixe très faible (alpha=0,0001) ; Cox Elastic Net pour les protéines et le combiné, mélange L1/L2 fixé à 0,5. Les variables cliniques du Cox combiné ne sont pas pénalisées. Fractions d'alpha maximal : 1 ; 0,5 ; 0,2 ; 0,1 ; 0,05. Alpha maximal est estimé sur chaque apprentissage. Choix le plus parcimonieux dans une marge de 0,01 du meilleur C-index interne, puis pénalisation la plus forte.
- Rémission : régressions logistiques L2, C dans {0,001 ; 0,01 ; 0,1 ; 1 ; 10}. Toutes les variables sont pénalisées, y compris les variables cliniques dans le modèle combiné, mais pas l'interception. Choix de la pénalisation la plus forte dans une marge de Brier de 0,005 du meilleur score interne. Il ne s'agit donc pas d'un test emboîté strict de l'ajout des protéines.

Validation croisée imbriquée 5 partitions externes × 3 partitions internes, une répétition, graine 20261031. Stratification conjointe décès/CR1 ; mêmes patients et partitions pour tous les modèles. Les protéines constantes sont retirées sur l'apprentissage ; scaling et hyperparamètres sont appris sans les patients évalués. Toute convergence problématique est enregistrée et invalide le réglage concerné. Une récupération numérique par chemins de pénalisation plus courts est autorisée sur les seules données d'apprentissage. Les scores des partitions ne sont pas des expériences indépendantes.

Les modèles finaux sont sélectionnés par validation croisée interne sur toute la découverte puis réentraînés sur ces 177 patients. Les coefficients, paramètres, empreintes des sources, du protocole, du code et des objets entraînés sont sauvegardés avant la phase externe.

## Harmonisation unique fixée avant évaluation externe

Les protéines de découverte sont centrées/réduites avec leurs moyennes et écarts-types de découverte (ddof=0). Les rapports SILAC de validation sont centrés/réduits avec leurs propres moyennes et écarts-types sur les 75 protéomes. Une protéine constante dans la validation reçoit z=0. Les variables cliniques restent transformées avec les paramètres de découverte. Les valeurs log2 sont conservées.

Il s'agit d'une adaptation transductive à un ensemble de 75 patients sans utilisation de leurs issues. Le centrage supprime aussi des différences biologiques moyennes et ne garantit pas l'équivalence des techniques. Aucune alternative min-max, robuste, rangs ou ComBat n'est comparée sur les performances externes. Aucune recalibration externe des probabilités ni optimisation du seuil n'est réalisée. La survie de base provient de la découverte : son transport peut être imparfait.

La procédure écrit les prédictions externes et leurs empreintes avant de charger les issues de validation. La référence clinique et les modèles enrichis sont évalués sur les mêmes 75 patients. La rémission et la survie restent des analyses séparées ; leurs scores ne se comparent pas directement entre tâches.

## Incertitude et restitution

Intervalles percentiles à 95 % par 500 bootstrap appariés des patients externes, avec différences combiné moins clinique. Ils sont conditionnels aux modèles entraînés et à l'adaptation déjà effectuée ; ils n'intègrent pas l'incertitude d'entraînement ou d'estimation du scaling cible. La calibration est décrite par tertiles de probabilités, sans réajuster les modèles. Les effectifs à risque à 12/24 mois et les censures précoces sont rapportés.

Une absence d'amélioration, une dégradation ou une mauvaise calibration est conservée dans les résultats. Les résultats externes ne déclenchent aucun choix rétrospectif de transformation, variable, hyperparamètre ou seuil.

## Exécution

`scripts/run_imputed_validation.py prepare`, puis `internal`, puis `external`. La phase externe exige des modèles verrouillés et refuse de réécrire une évaluation déjà terminée. Les résultats sont dans `outputs/04_impute_sexe_remission_validation/`. Les trois premières étapes historiques restent inchangées.

## Références

- Jayavelu et al., article local, STAR Methods, Patient samples : critères CR1, traitements et populations.
- https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.linear_model.CoxnetSurvivalAnalysis.html
- https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html
- https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html
