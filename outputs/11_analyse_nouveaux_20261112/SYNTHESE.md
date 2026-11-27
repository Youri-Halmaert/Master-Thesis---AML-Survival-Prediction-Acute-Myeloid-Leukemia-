# Analyses prioritaires : BeatAML et CPTAC

Pour les conclusions à présenter au tuteur : [Lecture des résultats](LECTURE_RESULTATS.md). Pour consulter les tableaux et figures : [Notebook exécuté](11_analyse_nouveaux_datasets.ipynb).

Calculs du 12 novembre 2026. Données sources et analyses antérieures conservées.

## Ce qui a été réalisé

Deux analyses indépendantes, huit modèles par cohorte (référence Kaplan–Meier, Cox clinique, Cox elastic net protéines/combiné, PCA + Cox protéines/combiné, forêts de survie protéines/combinée). Validation imbriquée 5 × 3. Les deux protéines cibles et la sélection personnelle restent pour une phase ultérieure.

## Populations retenues

| Cohorte | Patients | Décès | Protéines fournies |
|---|---:|---:|---:|
| BeatAML | 127 | 70 | 8059 |
| CPTAC | 159 | 104 | 9329 |

BeatAML : AML au diagnostic initial, durée positive. Neuf pertes de suivi sont censurées au dernier suivi conformément au dictionnaire, avec un indicateur conservé. Deux ELN ambigus et un âge manquant sont gérés sans exclusion dépendante du résultat. La population diffère des 192 protéomes bruts.

CPTAC : un échantillon par cas, priorité moelle, exclusion des doublons et des correspondances ambiguës. Les 159 patients incluent 104 décès. Les 217 colonnes de patients du TSV ne sont pas 217 patients indépendants. La table de correspondance et les motifs sont exportés.

## Limite déterminante : survie CPTAC

Avec l’autorisation de l’utilisateur, la cible principale provisoire est « Days to last contact or death » + Status. Deux durées nulles sont exclues. Le point de départ reste non confirmé. Parmi les 159 patients analysés, 58 décès ont une durée différente dans Death. Les scores CPTAC ci-dessous sont donc conditionnels à cette construction, et ne doivent pas être présentés comme validation d’un pronostic clinique.

La sensibilité conserve les mêmes patients et plis, utilise Death chez les décédés et la durée principale chez les vivants, puis réentraîne Cox clinique et PCA + Cox combiné. Cette combinaison peut elle-même mélanger des origines temporelles : elle teste l’instabilité du codage, sans valider une définition.

## Performances globales

Moyennes des cinq plis externes. C-index : plus élevé = meilleur ordre des risques ; Brier : plus faible = meilleure précision des probabilités. n.e. signifie non estimable sur les cinq plis, jamais zéro. Les scores servent à comparer les modèles dans une même cohorte ; les différences entre cohortes ne mesurent pas un effet de pays.

### BeatAML

| model | plis | harrell | uno36 | brier12 | brier24 |
| --- | --- | --- | --- | --- | --- |
| Cox clinique | 5 | 0.760 | 0.760 | 0.174 | 0.168 |
| Forêt de survie combinée | 5 | 0.640 | 0.635 | 0.236 | 0.240 |
| Forêt de survie protéines | 5 | 0.645 | 0.636 | 0.231 | 0.242 |
| Cox elastic net combiné | 5 | 0.746 | 0.747 | 0.218 | 0.186 |
| Cox elastic net protéines | 5 | 0.637 | 0.637 | 0.264 | 0.233 |
| Kaplan–Meier | 5 | 0.500 | 0.500 | 0.247 | 0.252 |
| PCA + Cox combiné | 5 | 0.775 | 0.770 | 0.176 | 0.162 |
| PCA + Cox protéines | 5 | 0.695 | 0.692 | 0.215 | 0.202 |

![Modèles BeatAML](results/figures/BeatAML_modeles.png)

![Calibration BeatAML](results/figures/BeatAML_calibration.png)

### CPTAC

| model | plis | harrell | uno36 | brier12 | brier24 |
| --- | --- | --- | --- | --- | --- |
| Cox clinique | 5 | 0.614 | 0.621 | 0.236 | 0.180 |
| Forêt de survie combinée | 5 | 0.576 | 0.573 | 0.246 | 0.211 |
| Forêt de survie protéines | 5 | 0.594 | 0.593 | 0.242 | 0.202 |
| Cox elastic net combiné | 5 | 0.592 | 0.586 | 0.271 | 0.194 |
| Cox elastic net protéines | 5 | 0.589 | 0.582 | 0.271 | 0.200 |
| Kaplan–Meier | 5 | 0.500 | 0.500 | 0.255 | 0.218 |
| PCA + Cox combiné | 5 | 0.647 | 0.647 | 0.222 | 0.174 |
| PCA + Cox protéines | 5 | 0.591 | 0.587 | 0.235 | 0.210 |

![Modèles CPTAC](results/figures/CPTAC_modeles.png)

![Calibration CPTAC](results/figures/CPTAC_calibration.png)

## Résultats séparés par ELN

Le même modèle global est évalué au sein de chaque groupe. Les C-index sont calculés uniquement sur les paires de patients appartenant au même pli : aucun mélange de scores bruts provenant de modèles différents. Les tableaux ci-dessous montrent Cox clinique et PCA + Cox combiné comme comparateurs fixés, pas comme gagnants sélectionnés après examen des résultats. Tous les modèles, sexes et classes d’âge figurent dans resultats_sous_groupes.csv.

### BeatAML

| model | groupe | n | deces | cindex_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Cox clinique | Adverse | 46 | 30 | 0.634 | 0.518 | 0.782 | False |
| Cox clinique | Favorable | 54 | 19 | 0.779 | 0.653 | 0.900 | False |
| Cox clinique | FavorableOrIntermediate | 1 | 0 | n.e. | n.e. | n.e. | True |
| Cox clinique | Intermediate | 25 | 20 | 0.734 | 0.521 | 0.917 | False |
| Cox clinique | IntermediateOrAdverse | 1 | 1 | n.e. | n.e. | n.e. | True |
| PCA + Cox combiné | Adverse | 46 | 30 | 0.664 | 0.514 | 0.816 | False |
| PCA + Cox combiné | Favorable | 54 | 19 | 0.750 | 0.612 | 0.868 | False |
| PCA + Cox combiné | FavorableOrIntermediate | 1 | 0 | n.e. | n.e. | n.e. | True |
| PCA + Cox combiné | Intermediate | 25 | 20 | 0.723 | 0.480 | 0.913 | False |
| PCA + Cox combiné | IntermediateOrAdverse | 1 | 1 | n.e. | n.e. | n.e. | True |

![Survie BeatAML](results/figures/BeatAML_survie.png)

![Qualité BeatAML](results/figures/BeatAML_qualite_pca.png)

### CPTAC

| model | groupe | n | deces | cindex_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Cox clinique | Adverse | 62 | 37 | 0.626 | 0.528 | 0.734 | False |
| Cox clinique | Favorable | 39 | 26 | 0.635 | 0.502 | 0.766 | False |
| Cox clinique | Intermediate | 47 | 34 | 0.652 | 0.527 | 0.752 | False |
| Cox clinique | Missing | 11 | 7 | 0.500 | 0.000 | 1.000 | True |
| PCA + Cox combiné | Adverse | 62 | 37 | 0.648 | 0.536 | 0.757 | False |
| PCA + Cox combiné | Favorable | 39 | 26 | 0.704 | 0.566 | 0.856 | False |
| PCA + Cox combiné | Intermediate | 47 | 34 | 0.646 | 0.519 | 0.755 | False |
| PCA + Cox combiné | Missing | 11 | 7 | 0.667 | 0.000 | 1.000 | True |

![Survie CPTAC](results/figures/CPTAC_survie.png)

![Qualité CPTAC](results/figures/CPTAC_qualite_pca.png)

## Performances par sexe et âge

### BeatAML

| model | variable | groupe | n | deces | cindex_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Cox clinique | sex | f | 65 | 31 | 0.816 | 0.745 | 0.905 | False |
| Cox clinique | sex | m | 62 | 39 | 0.713 | 0.611 | 0.813 | False |
| Cox clinique | age_group | 40-59 | 35 | 18 | 0.783 | 0.644 | 0.922 | False |
| Cox clinique | age_group | <40 | 27 | 6 | 0.727 | 0.215 | 1.000 | False |
| Cox clinique | age_group | >=60 | 64 | 45 | 0.655 | 0.531 | 0.768 | False |
| Cox clinique | age_group | Missing | 1 | 1 | n.e. | n.e. | n.e. | True |
| PCA + Cox combiné | sex | f | 65 | 31 | 0.817 | 0.729 | 0.902 | False |
| PCA + Cox combiné | sex | m | 62 | 39 | 0.736 | 0.628 | 0.829 | False |
| PCA + Cox combiné | age_group | 40-59 | 35 | 18 | 0.737 | 0.559 | 0.901 | False |
| PCA + Cox combiné | age_group | <40 | 27 | 6 | 0.591 | 0.000 | 0.889 | False |
| PCA + Cox combiné | age_group | >=60 | 64 | 45 | 0.675 | 0.576 | 0.766 | False |
| PCA + Cox combiné | age_group | Missing | 1 | 1 | n.e. | n.e. | n.e. | True |

### CPTAC

| model | variable | groupe | n | deces | cindex_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Cox clinique | sex | f | 94 | 64 | 0.590 | 0.509 | 0.690 | False |
| Cox clinique | sex | m | 65 | 40 | 0.633 | 0.523 | 0.722 | False |
| Cox clinique | age_group | 40-59 | 44 | 27 | 0.616 | 0.448 | 0.778 | False |
| Cox clinique | age_group | <40 | 30 | 10 | 0.369 | 0.106 | 0.606 | False |
| Cox clinique | age_group | >=60 | 85 | 67 | 0.500 | 0.410 | 0.596 | False |
| PCA + Cox combiné | sex | f | 94 | 64 | 0.643 | 0.567 | 0.730 | False |
| PCA + Cox combiné | sex | m | 65 | 40 | 0.664 | 0.575 | 0.760 | False |
| PCA + Cox combiné | age_group | 40-59 | 44 | 27 | 0.682 | 0.546 | 0.813 | False |
| PCA + Cox combiné | age_group | <40 | 30 | 10 | 0.500 | 0.238 | 0.770 | False |
| PCA + Cox combiné | age_group | >=60 | 85 | 67 | 0.573 | 0.497 | 0.648 | False |

Les intervalles sont des bootstrap conditionnels (300 rééchantillonnages à l’intérieur des plis), modèles figés. Ils ne couvrent pas l’incertitude du réentraînement. Les groupes <20 patients ou <5 décès sont signalés ; les classes ELN ambiguës d’un seul patient ne permettent pas d’estimer une performance.

## Sensibilité à la durée CPTAC

| model | uno36_principal | uno36_alternatif | brier12_principal | brier12_alternatif | brier24_principal | brier24_alternatif |
| --- | --- | --- | --- | --- | --- | --- |
| clinical | 0.621 | 0.655 | 0.236 | 0.209 | 0.180 | 0.174 |
| null | 0.500 | 0.500 | 0.255 | 0.250 | 0.218 | 0.219 |
| pca_combined | 0.647 | 0.660 | 0.222 | 0.196 | 0.174 | 0.178 |

## Contrôles et limites

- Imputation médiane, filtre de disponibilité à 80 %, retrait des constantes, z-scores et PCA appris dans chaque entraînement. Les paramètres des modèles sont choisis sur les trois plis internes uniquement.
- Prédictions hors entraînement pour chaque patient ; partitions et modèles sauvegardés. Aucun réentraînement global n’est présenté comme une évaluation.
- Les versions ELN diffèrent : BeatAML 2017 ; CPTAC rattaché à la référence 2022 de l’article, sans harmonisation artificielle.
- Données déjà prétraitées par les auteurs ; leur correction de lot globale n’est pas rejouable dans les plis. Version de correction du TSV CPTAC encore non confirmée.
- Une seule répétition de validation croisée : résultats exploratoires et sensibles au découpage. Les grilles, indicatrices de données manquantes et pénalisation clinique sont documentées ; ce n’est pas une reproduction identique des 26 variantes chinoises.
- Les Kaplan–Meier et la PCA descriptive utilisent toute la cohorte et ne servent ni à choisir ni à évaluer les modèles. Pas de preuve de valeur clinique ajoutée sur la seule comparaison de scores.

Une fiche EXPLIQUER_COX.md fournit une explication de la vraisemblance partielle avec un exemple à trois patients. Les figures de calibration sont descriptives, par tertiles de probabilités hors entraînement ; les effectifs encore à risque sont exportés et les courbes ne sont pas une validation externe.

## Prochaine étape

Confirmer les définitions de survie CPTAC avec la source/tuteur ; ensuite approfondir la stabilité des modèles et préparer les protéines communes aux quatre ensembles. Ne pas fusionner les cohortes avant d’avoir figé les cibles, les populations et les versions ELN.

## Sources et reproduction

Voir PROTOCOLE.md, results/sources.json et les manifests par cohorte. Les dictionnaires et Table5 proviennent des fichiers locaux. La recherche web a retrouvé la publication et le dépôt FunMap, sans résoudre le temps zéro : https://www.nature.com/articles/s43018-026-01175-6 ; https://github.com/bzhanglab/funmap_aml. Les pages locales des méthodes décrivent les corrections et la population mais ne lèvent pas la contradiction entre les deux colonnes de durée.

Exécution dans l’environnement Python du projet : prepare.py, test_pipeline.py, model.py, report.py. Le protocole est enregistré avant les scores ; les checkpoints refusent une reprise avec code/protocole modifié.
