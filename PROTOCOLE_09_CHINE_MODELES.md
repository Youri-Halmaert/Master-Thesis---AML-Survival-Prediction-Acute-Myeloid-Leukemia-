# Modèles comparables dans la cohorte chinoise

Plan fixé le 7 novembre 2026 avant les nouveaux scores. Réentraînement interne
sur les 374 patients chinois fournis, et non transfert de modèles allemands.
OS principal, EFS secondaire distinct de CR1. CR1 absente : aucune classification
de rémission ni optimisation de seuil possible. Population conservée comme dans
l'analyse chinoise 05 (incluant APL, mineurs et tous traitements).

26 variantes analogues aux analyses allemandes 06–08 pour chaque critère :
8 références/protéome/PCA/forêts (06), 6 clinique + Target proteins (07),
11 modèles optimisés et leur stratégie de sélection interne (08).
06/07 : une répétition de 5 plis externes × 3 internes. 08 : trois répétitions.
Graines 20261104, 20262104, 20263104. Stratification par événement du critère.
Les modèles partagent les partitions au sein d'un critère ; OS et EFS peuvent
avoir des partitions différentes. Chaque patient est testé une fois par répétition.

Âge, sexe et ELN2017. Pas d'indicatrice de cohorte artificielle. Standardisation
apprise sur l'entraînement de chaque pli. Pas de nouvelle transformation log.
Durées en jours / 30,4375 comme dans le protocole chinois 05. Données publiées
déjà corrigées des effets de lot : ce prétraitement global n'est pas réestimable.

Protéome complet : les 10 016 groupes fournis, retrait des constantes seulement
sur l'entraînement. Panels : correspondance par accession UniProt exacte des
sept protéines allemandes, CYRIB = FAM49B. Voies Reactome identiques à 08 :
R-HSA-611105, R-HSA-109581, R-HSA-9615933. Un représentant par gène non ambigu,
premier groupe par ordre lexicographique (sans consulter les résultats), puis
moyenne des abondances standardisées et standardisation du score sur entraînement.

Grilles identiques à 06/07/08, avec quatre covariables cliniques au lieu de cinq.
PCA 06 : 5 ou 15 composantes non standardisées. PCA 07 : 1/2/3/5 pour Mito,
1/2 pour BCL2/CD47. PCA 08 : 2/5/10/15/25 composantes standardisées.
Forêts : 200 arbres en 06/07, 100 en 08. Cox elastic-net en 06/07, Cox ridge en 08.
Budget numérique Cox elastic-net de 10 000 itérations, déjà utilisé en Chine 05,
au lieu des 200 000 en Allemagne. Aucun candidat non convergé accepté.
Trois plis internes réussis requis ; choix par Uno à 36 mois, égalités par ordre
de grille. Si aucun candidat valide, variante explicitement indisponible, jamais
remplacée par un autre modèle. Sélection interne 08 seulement si tous les modèles
concurrents ont été correctement évalués.

Métriques identiques : Uno à 36 mois, Harrell, Brier 12 et 24 mois. IPCW appris
sur entraînement, censure administrative à 48 mois pour Uno/Brier. Moyenne des
plis puis des répétitions. Pas de faux sous-groupes exploration/validation.
Calibration descriptive par tertiles hors entraînement, par répétition.
SHAP sur les modèles 06/07 : exact pour les scores linéaires, Monte-Carlo 32
permutations pour les forêts (clinique + 15 groupes choisis sur entraînement +
reste pour le protéome complet). Vérification d'additivité et erreurs MC exportées.

Résultats dans outputs/09_chine_modeles, avec prédictions hors entraînement,
partitions, paramètres retenus, erreurs numériques, couverture des voies,
empreintes des sources et checkpoints. Les anciens résultats sont conservés.
Pas de validation externe indépendante ni comparaison causale entre pays.
