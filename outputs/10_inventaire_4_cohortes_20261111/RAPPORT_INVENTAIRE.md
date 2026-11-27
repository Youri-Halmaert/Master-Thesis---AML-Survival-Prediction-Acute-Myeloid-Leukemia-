# Étape 1 — Inventaire des quatre jeux de données

Audit du 11 novembre 2026. Sources lues dans le dossier « Projet de recherche ». Aucun fichier source ni résultat de modèle n’a été modifié. Aucun modèle n’a été entraîné.

Les quatre jeux sont Allemagne, Chine, BeatAML et CPTAC AML (Nature Cancer 2026). L’Allemagne comprend deux sous-cohortes distinctes, conservées séparément ci-dessous. L’inventaire des fichiers et des variables est terminé ; certaines définitions doivent être clarifiées avant de construire une population commune de prédiction.

## 1. Effectifs réellement disponibles

Les effectifs ci-dessous sont ceux disposant de données protéomiques et cliniques appariables, avant exclusions de qualité, de diagnostic ou de suivi.

| Ensemble | Lignes cliniques source | Patients avec protéome | Décès renseignés | Vivants / censurés au statut connu | Autre statut vital |
|---|---:|---:|---:|---:|---:|
| Allemagne découverte | 177 | 177 | 67 | 110 | 0 |
| Allemagne validation | 75 | 75 | 31 | 44 | 0 |
| Chine | 374 | 374 | 131 | 243 | 0 |
| BeatAML | 210 | 192 | 119 | 59 | 14 Unknown |
| CPTAC AML | 173 | 163 | 108 | 55 | 0 |

Les effectifs allemands totalisent 252 patients. Les 18 lignes cliniques BeatAML et les 10 lignes cliniques CPTAC sans correspondance dans les matrices fournies ne sont pas des observations protéomiques disponibles. Ce constat ne signifie pas que ces données n’existent pas dans d’autres dépôts.

Pour CPTAC, les 163 identifiants de cas correspondent à 217 mesures : 111 cas avec une mesure, 50 avec deux, 2 avec trois. Le fichier comprend également quatre POOL et deux familles de valeurs, « Log Ratio » et « Unshared Log Ratio ». Les statistiques de cet inventaire portent uniquement sur « Log Ratio », hors POOL, sans agréger les répétitions. Le choix de cette famille n’est pas encore un choix définitif pour la modélisation.

La Table5 documente 131 échantillons de moelle et 86 de sang périphérique, 8 lignes avec MS.Use=False et une note identifiant un doublon sous un autre identifiant à exclure. Les 163 cas sont donc un effectif brut d’identifiants, pas encore un effectif final de patients biologiquement indépendants. Utiliser Table5 pour préparer une table de correspondance explicite avant toute partition entraînement/test.

## 2. Protéomes et données manquantes

| Matrice fournie | Lignes protéiques / gènes | Colonnes de mesure | Valeurs manquantes |
|---|---:|---:|---:|
| Allemagne découverte, non imputée | 6 536 | 177 | 14,99 % |
| Allemagne découverte, imputée | 5 207 | 177 | 0 % |
| Allemagne validation, imputée | 5 023 | 75 | 0 % |
| Chine, après correction des lots | 10 016 | 374 | 0 % |
| BeatAML, après correction des lots | 8 059 | 192 | 2,49 % |
| CPTAC, Log Ratio hors POOL | 9 329 | 217 | 4,01 % |

Ces nombres ne sont pas directement des nombres de protéines communes : Allemagne et Chine contiennent des groupes protéiques, BeatAML et CPTAC des lignes identifiées par gène. Les identifiants de ligne examinés sont uniques et renseignés ; aucune valeur infinie ou texte non numérique inattendu n’a été trouvée dans les matrices numériques analysées. La matrice allemande non imputée contient six lignes entièrement manquantes.

Dans CPTAC, les trois lignes Mean, Median et StdDev ont été retirées du comptage. Les annotations Gene, NCBIGeneID, Authority, Description, Organism, Chromosome et Locus ne sont pas des échantillons. Les noms de gènes doivent être harmonisés avec PG.Genes / Gene names des cohortes allemandes et chinoise ; l’intersection n’a pas été calculée à cette étape.

Méthodes et transformations documentées :

- Allemagne découverte : protéomique sans marquage, intensités log2 ; versions non imputée et imputée. La ligne de fichiers d’acquisition est technique et n’est pas une protéine.
- Allemagne validation : SILAC, ratios log2 échantillon/standard, données imputées. Échelle différente de la découverte.
- Chine : correction des lots indiquée par le fichier et le protocole local. Aucun logarithme supplémentaire n’a été appliqué. L’absence de valeurs manquantes ne démontre pas l’absence d’imputation antérieure.
- BeatAML : TMT, agrégation au gène, valeurs relatives log2 centrées ; fichier explicitement corrigé des lots. L’article décrit une correction du lot et de la masse chargée.
- CPTAC : TMT18, ratios logarithmiques ; l’article décrit des versions corrigées et non corrigées des données. Le statut exact du TSV fourni concernant la correction des globules rouges/pureté/source doit être confirmé.

Les fichiers RNA-seq chinois et BeatAML, ainsi que les fichiers de métabolomique/lipidomique CPTAC, sont recensés comme données complémentaires, pas comme protéines. Les deux fichiers CPTAC portant une extension .xls sont en réalité du texte CSV.

## 3. Survie : champs, codages et limites

| Ensemble | Durée | Statut | Unité / origine du suivi |
|---|---|---|---|
| Allemagne découverte et validation | OS [months] | Death Event : 1 décès, 0 censure | Mois ; origine diagnostic selon le dictionnaire du projet, à conserver dans la documentation |
| Chine | OS | OS_status : 1 événement, 0 censure selon protocole local | Jours selon confirmation du tuteur consignée dans PROTOCOLE_05_CHINE.md ; origine exacte à documenter par la source |
| BeatAML | overallSurvival | vitalStatus : Dead / Alive / Unknown | Jours depuis le diagnostic de l’hémopathie au moment du prélèvement jusqu’au dernier suivi, selon DataDictionary |
| CPTAC | Days to last contact or death et Death | Status : Deceased / Living | Jours pour la première colonne ; définition de Death et origine exacte à clarifier |

**CPTAC : ne pas construire la cible de survie avant clarification.** Death contient des valeurs numériques non binaires, présentes pour les décès, mais ne doit pas être interprétée comme event=0/1. Cette colonne diffère de Days to last contact or death pour 67 des 117 décès de la table complète, dont 61 des 108 décès avec protéome. Ces différences ne permettent pas de déterminer laquelle des durées est appropriée ni si leurs points de départ sont identiques. Deux patients avec protéome sont Deceased avec Days to last contact or death=0. L’inventaire les compte sans corriger les données.

**BeatAML : Unknown ne signifie pas automatiquement survie inconnue inutilisable.** Le dictionnaire précise que Unknown avec une durée renseignée désigne une perte de suivi. Les 14 cas appariés ont une durée renseignée, dont un à zéro. Leur éventuel codage comme censurés doit conserver un indicateur de perte de suivi et suivre la définition documentée. Un autre patient Alive a une durée nulle. Le chiffre de 177 observations à durée positive et statut explicitement Dead/Alive est un contrôle descriptif, pas la population finale recommandée : 13 pertes de suivi à durée positive peuvent potentiellement s’y ajouter.

Toutes les durées allemandes et chinoises sont renseignées et strictement positives. Les fichiers allemands comportent aussi RFS et rémission CR1 ; la Chine comporte EFS. Ces critères ne doivent pas être assimilés à l’OS ni fusionnés entre eux.

## 4. Groupes ELN, sexe et âge

Effectifs parmi les patients avec protéome. Les espaces terminaux des libellés sont retirés pour le comptage seulement, sans modifier les sources.

| Ensemble | Favorable | Intermediate | Adverse | Manquant | Ambigu |
|---|---:|---:|---:|---:|---:|
| Allemagne découverte | 57 | 84 | 36 | 0 | 0 |
| Allemagne validation | 49 | 25 | 0 | 1 | 0 |
| Chine | 186 | 69 | 119 | 0 | 0 |
| BeatAML | 54 | 26 | 46 | 64 | 2 |
| CPTAC | 41 | 48 | 63 | 11 | 0 |

Allemagne découverte, Chine et BeatAML : ELN 2017 explicitement indiqué. Allemagne validation : colonne ELN sans année ; ne pas affirmer ELN 2017 uniquement parce qu’un ancien chargeur renomme la colonne. CPTAC : le texte de l’article renvoie à la référence ELN 2022 (pages 3 et 20 du PDF), tandis que la colonne est simplement ELN_classification. Conserver cette provenance et vérifier l’année effectivement appliquée aux annotations avant harmonisation.

Les catégories ambiguës BeatAML sont FavorableOrIntermediate et IntermediateOrAdverse, un cas chacune. Ne pas les affecter arbitrairement à une classe. Les 64 ELN manquants peuvent être liés au contexte de prélèvement : le dictionnaire limite la classification à certains diagnostics au diagnostic initial.

| Ensemble | Femmes | Hommes | Âge médian | Étendue | Âges manquants | Moins de 18 ans |
|---|---:|---:|---:|---|---:|---:|
| Allemagne découverte | 72 | 105 | 58,39 | 18,64–79,23 | 0 | 0 |
| Allemagne validation | 34 | 41 | 46 | 17–78 | 0 | 1 |
| Chine | 167 | 207 | 49 | 15–80 | 0 | 10 |
| BeatAML | 95 | 97 | 60 | 2–88 | 1 | 4 |
| CPTAC | 97 | 66 | 61 | 18–87 | 0 | 0 |

Les variables sont celles de sexe renseignées dans les sources (gender dans BeatAML est défini comme sexe dans son dictionnaire). Les nombres d’événements par groupe ELN et sexe sont fournis dans effectifs_sous_groupes.csv. Aucune classe d’âge n’est encore imposée.

## 5. Comparabilité des populations

BeatAML doit faire l’objet d’une définition de population avant reproduction : parmi les 192 observations, 184 sont codées AML au prélèvement, 5 leucémies de lignée ambiguë, 2 néoplasies myélodysplasiques/myéloprolifératives et 1 syndrome myélodysplasique. Seuls 131 prélèvements portent initialDiagnosisSpecimen=1 ; les 61 autres ne sont pas identifiés comme prélèvements initiaux sans traitement. On ne peut pas utiliser sans précaution un protéome mesuré après traitement pour prédire une survie débutant avant ce prélèvement. Proposition à figer : analyse principale AML au diagnostic initial, avec les autres contextes conservés séparément.

La Chine contient des mineurs et des traitements hétérogènes selon les données et le protocole existant. CPTAC est décrit par l’article comme une série de patients non traités, avec sources sang/moelle multiples. Les règles d’âge, de diagnostic et de moment de prélèvement doivent être établies avant le regroupement.

## 6. Points à résoudre, dans l’ordre

1. **CPTAC — cible de survie :** obtenir la définition de Death, de Days to last contact or death et du temps zéro ; expliquer les 67 divergences. Ne pas choisir une colonne en fonction des performances.
2. **CPTAC — échantillons :** utiliser Table5, MS.Use et les notes de doublons ; établir la correspondance aliquots/cas et une règle sang/moelle/répétitions. Les cas apparentés ne doivent jamais être répartis entre entraînement et test.
3. **BeatAML — population :** figer l’éligibilité AML au diagnostic initial ; documenter les pertes de suivi, durées nulles et l’âge manquant. Ne pas exclure automatiquement les Unknown ayant un suivi documenté.
4. **ELN — versions :** confirmer la version allemande de validation et les annotations CPTAC ; conserver classes manquantes/ambiguës. Produire d’abord des analyses dans chaque cohorte avec sa classification d’origine.
5. **Prétraitement — provenance :** confirmer la version du TSV CPTAC et documenter corrections/imputations déjà appliquées dans les autres cohortes. Aucune nouvelle transformation globale n’est effectuée ici.
6. **Critères communs :** consigner l’OS, le point de départ, la conversion jours/mois et les règles d’âge/diagnostic. L’harmonisation des gènes et l’intersection protéique appartiennent à l’étape ultérieure.

## 7. Fichiers de cet audit

- inventaire_fichiers.csv : fichiers sources, tailles et empreintes SHA-256.
- comparaison_clinique.csv : effectifs appariés, événements, âges, groupes et contrôles de durée.
- qualite_proteomes.csv : dimensions et valeurs manquantes par matrice.
- disponibilite_clinique.csv : disponibilité de chaque colonne clinique dans les populations appariées.
- effectifs_sous_groupes.csv : effectifs et événements par ELN et sexe.
- resultats_verifies.json : mêmes résultats numériques structurés.
- reproduire_inventaire.py : script de calcul en lecture seule des sources.

Le rapport et les tableaux sont un inventaire descriptif, pas un jeu de données nettoyé prêt à entraîner. Les compteurs de durée positive ne remplacent pas les décisions de population et de cible listées ci-dessus.

## 8. Provenance des constats

Chemins relatifs au projet, feuilles et champs utilisés :

- données allemandes/Data S1 Discovery Cohort.xlsx : Cover Sheet, Clinical Characteristics, Unimputed Proteome, Imputed Proteome.
- données allemandes/Data S3 Validation Cohort.xlsx : Cover Sheet, Clinical Characteristics, Imputed Proteome.
- données chinoises/blood_bld-2024-027692-mmc2.xlsx : Sheet1, en-tête ligne 2.
- données chinoises/Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv : toutes les valeurs protéomiques.
- PROTOCOLE_05_CHINE.md et src/aml_data.py : conventions déjà documentées dans le projet, distinguées des confirmations directes des publications.
- nouvelles données/BeatAML/BeatAML/PNNL_clinical_summary_12_08_2021_updated_OS_4patients_02_28_2022.xlsx : Summary et DataDictionary.
- nouvelles données/BeatAML/BeatAML/global_beataml_batch_corrected(1).csv : matrice protéomique.
- nouvelles données/BeatAML/BeatAML/1-s2.0-S2666379123005761-main.pdf : méthodes protéomiques, pages PDF 18–19.
- nouvelles données/Nature Cancer 2026 OneDrive_2026-07-15/Nature Cancer 2026/43018_2026_1175_MOESM3_ESM.xlsx : README, Table1 et Table5.
- Même dossier CPTAC : CPTAC3_AML_Discovery_Proteome.tmt18.tsv ; s43018-026-01175-6.pdf, pages PDF 3, 15 et 20 pour population, corrections et référence ELN.

Des analyses chinoises existent déjà dans le projet (étapes 05 et 09). Leur existence est constatée ; leurs performances et leur conformité n’ont pas été réauditées à cette étape.
