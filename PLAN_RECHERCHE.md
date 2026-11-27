# Plan de recherche : protéomique et survie dans la leucémie aiguë myéloïde

Version de travail du 14 octobre 2026. Ce document prépare la discussion avec le tuteur. Aucun modèle prédictif n'a été entraîné lors de la revue. Le notebook de prise en main a ensuite été créé et exécuté ; les huit anciens fichiers d'analyse ont été supprimés à la demande de l'utilisateur après vérification de son fonctionnement. L'article et les classeurs sources sont conservés.

## 1. Question scientifique proposée

**Les profils protéomiques mesurés avant traitement améliorent-ils la prédiction de la survie globale des patients atteints de leucémie aiguë myéloïde, par rapport à l'âge et à la classification ELN, et quelles protéines ou voies biologiques portent une information pronostique stable ?**

Deux objectifs complémentaires :

1. Prédiction : comparer un modèle clinique, un modèle protéomique et un modèle combiné sur les mêmes patients et les mêmes partitions.
2. Interprétation : identifier des associations pronostiques et des signatures stables, avec une attention aux voies mitochondriales suggérées par l'article.

Avancement : la prise en main descriptive a été exécutée sur les 177 patients. L'analyse des associations utilise ensuite 174 patients (66 décès), après exclusion provisoire de F11, F86 et F132 validée par l'utilisateur. Elle privilégie les mesures observées, sans imputation, et rapporte les effectifs par protéine ; des sensibilités ciblées utilisent le fichier imputé publié et la cohorte complète. L'étape 3 a été exécutée : stabilité des candidats et comparaison par validation croisée imbriquée, avec tout le prétraitement appris dans les partitions. Le C-index de Uno moyen à 36 mois est de 0,735 pour âge + ELN, de 0,620 pour les protéines seules et de 0,753 pour le combiné. PTDSS2 est sélectionnée dans 14 des 15 apprentissages des deux modèles Elastic Net. Ce gain interne modeste demande confirmation ; la validation externe reste une étape ultérieure. Les résultats, limites et détails de reprise numérique sont dans `outputs/03_stabilite_prediction/SYNTHESE.md`.

L'objectif exploratoire porte sur le pronostic parmi des patients déjà atteints de LAM. Les cohortes principales ne comportent pas de témoins sains : elles ne permettent pas à elles seules d'identifier ce qui cause la maladie ou de construire un diagnostic LAM versus sain.

Le résultat attendu est une estimation de la fonction de survie conditionnelle S(t | profil), notamment à 12 et 24 mois si le suivi le permet. Une médiane prédite ne sera présentée que si la courbe atteint 50 % dans une période suffisamment documentée. Une plage de temps issue de quantiles et un intervalle de confiance sur une probabilité de survie sont deux objets différents ; le choix d'une plage individuelle exige une méthode et une validation spécifiques. La priorité du semestre est la prédiction probabiliste avec évaluation de sa calibration.

## 2. Ce que montre l'article

Référence : Jayavelu et al., *The proteogenomic subtypes of acute myeloid leukemia*, Cancer Cell, 2022, DOI : https://doi.org/10.1016/j.ccell.2022.02.006.

- L'étude porte sur 252 patients : 177 en découverte et 75 en validation.
- Elle identifie 9 564 groupes de protéines sur l'ensemble de l'étude. Cela ne correspond pas à 9 564 gènes mesurés chez chacun des patients.
- Elle définit cinq sous-types protéomiques, après fusion de deux des six clusters initiaux.
- Le sous-type Mito-AML est associé à une survie plus courte sous chimiothérapie intensive. C'est une hypothèse biologique à examiner, sans présupposer qu'elle explique tout le signal pronostique.
- Le modèle d'apprentissage supervisé de l'article classe Mito versus non-Mito avec une signature de 31 protéines. Il ne prédit pas directement le temps de survie individuel.
- La survie globale est définie depuis le diagnostic jusqu'au décès ou au dernier suivi. Les cohortes comprennent des patients nouvellement diagnostiqués traités par induction intensive. La première provient de Francfort, sur 2012-2019 ; la seconde du réseau SAL, sur 1997-2009.
- Les auteurs utilisent largement le protéome non imputé, notamment avec une PCA probabiliste. Lorsque nécessaire, ils filtrent à 80 % de valeurs valides puis utilisent une imputation gaussienne de faibles abondances dans Perseus. Une imputation par moyenne n'est donc pas une reproduction de leur protocole.

Les conclusions de notre projet seront conditionnelles à ces populations, à ces traitements et à ces périodes. La validation entre ces cohortes ne suffit pas à établir la transportabilité à tous les patients ou à d'autres traitements.

## 3. Inventaire vérifié des fichiers

Les chiffres ci-dessous viennent d'une lecture directe des classeurs, après séparation des lignes d'en-tête et des colonnes d'annotation.

| Élément | Découverte, Data S1 | Validation, Data S3 |
| --- | ---: | ---: |
| Patients cliniques | 177 | 75 |
| Décès observés, Death Event = 1 | 67 | 31 |
| Patients censurés, Death Event = 0 | 110 | 44 |
| OS et indicateur de décès manquants | 0 | 0 |
| Âge médian dans les fichiers, années | 58,4 | 46 |
| Lignes du protéome non imputé | 6 536 | Non disponible dans ce classeur |
| Lignes du protéome imputé | 5 207 | 5 023 |
| Patients protéomiques distincts appariés aux données cliniques | 177 | 75 |
| Mesure publiée | Intensités transformées en log2, label-free | Rapports échantillon/standard en log2, Super-SILAC |

La matrice imputée de découverte est complète sur les 177 colonnes de patients. La matrice imputée de validation est complète sur les 75 colonnes de patients. Le calcul initial sur les 6 536 lignes non imputées donne environ 15 % de valeurs manquantes ; six lignes ne contiennent aucune valeur numérique observée. Les lignes ne représentent pas nécessairement des gènes uniques : certaines annotations contiennent plusieurs accessions ou plusieurs symboles.

Points à vérifier et documenter avant les analyses :

- Le papier annonce 6 522 protéines en découverte, tandis que le classeur non imputé contient 6 536 lignes avec accessions. Quatorze lignes ont une annotation de gène vide. Cette coïncidence est une piste de réconciliation, pas une preuve du critère de comptage utilisé par les auteurs.
- Dans Data S3, une valeur ELN est absente ; le tableau du papier annonce un patient défavorable. Ne pas remplir cette valeur automatiquement.
- Une valeur d'âge de 17 ans dans Data S3 diffère de la borne de 18 ans annoncée dans l'article. Vérifier contre les informations de participants, sans corriger arbitrairement.
- Les répartitions ELN diffèrent fortement : 57 favorables, 84 intermédiaires et 36 défavorables dans Data S1 ; 49 favorables, 25 intermédiaires et une valeur absente dans Data S3.
- Le fichier Study participants contient des métadonnées de plusieurs expériences. Ce n'est pas une nouvelle cohorte indépendante à concaténer aux 252 patients.
- Les fichiers actuellement présents ne fournissent pas de colonne de sous-type Mito/non-Mito dans les tables cliniques. Il faut retrouver les annotations complémentaires et la signature exacte si l'on veut reproduire cette partie du papier.

## 4. Revue du travail existant

Les idées à conserver sont les descriptions cliniques, les courbes Kaplan-Meier, la PCA exploratoire et la correction des tests multiples. Leur implémentation doit être vérifiée avant réutilisation.

Le problème prioritaire concerne le chargement du protéome dans run_analysis.py et dans le notebook :

- La première colonne de Data S1 est le patient F103, et non une colonne de noms de protéines. Le code la transforme en index et retire ainsi un patient de la matrice.
- Les identifiants des protéines se trouvent dans les quatre dernières colonnes : PG.ProteinAccessions, PG.Genes, PG.UniProtIds et PG.ProteinNames.
- Le code traite ces quatre colonnes d'annotation comme des patients. La conversion numérique les transforme en valeurs manquantes. La figure de qualité présente effectivement quatre colonnes à 100 % de valeurs manquantes, qui ne sont pas quatre patients.
- La seconde ligne contient les noms techniques des acquisitions et doit être séparée des mesures.
- Le filtrage des valeurs manquantes est réalisé sur le fichier déjà imputé ; il ne décrit pas les données manquantes d'origine.
- L'histogramme des durées OS mélange décès et fins de suivi. Sa médiane arithmétique n'est pas la médiane de survie estimée par Kaplan-Meier.
- Les avertissements et les erreurs de Cox sont masqués. Les échecs de convergence devront être comptés et expliqués.
- Les résultats d'un Cox univarié ne sont pas ajustés sur l'âge et ELN. Des courbes sélectionnées et testées sur la même cohorte restent exploratoires.

Suite donnée : le chargement et la validation des données ont été repris dans 01_prise_en_main.ipynb. Après exécution et vérification, l'ancien notebook, explore_data.py, run_analysis.py et les cinq anciennes figures ont été supprimés à la demande de l'utilisateur. Les constats de cette revue restent documentés ici. Aucun résultat de protéines pronostiques n'est considéré comme validé à ce stade.

## 5. Protocole avant modélisation

### Définition des données et de la cible

Construire une table patients et une matrice patients x groupes de protéines, reliées par l'identifiant du patient. Conserver les accessions, les symboles de gènes et la provenance séparément. Vérifier les doublons et la correspondance exacte des identifiants. Toute règle de fusion de groupes ou d'isoformes devra être explicite et reproductible.

La cible est le couple (OS en mois, décès observé). Un patient censuré à 30 mois a une durée de survie supérieure à 30 mois, mais inconnue au-delà. Il ne faut ni considérer 30 mois comme sa date de décès ni supprimer les patients censurés.

Le point de prédiction principal est le diagnostic, avant traitement. La rémission CR1, les blastes à J15, le nombre de cycles effectivement reçus et la greffe ultérieure ne sont pas des entrées admissibles pour cette prédiction initiale. Une analyse du rôle de la greffe demanderait un autre cadre, éventuellement avec covariable dépendante du temps et des dates disponibles ; elle restera secondaire.

### Qualité et exploration

Décrire l'âge, le sexe, ELN, le type de LAM, les mutations disponibles, les événements et le suivi. Estimer le suivi par Kaplan-Meier inversé, puis identifier des horizons temporels avec suffisamment de patients à risque. Vérifier les valeurs manquantes avant imputation, les distributions par patient, les variances, les valeurs aberrantes et les acquisitions techniques.

Produire une PCA exploratoire avec une politique de données manquantes explicite. Colorer par ELN, âge, série d'acquisition et indicateur de décès, avec prudence sur toute coloration par durée observée. La PCA sur toute la cohorte sert à l'exploration ; une transformation utilisée pour prédire doit être ajustée dans chaque partition d'apprentissage.

Les intensités sont déjà en log2 : ne pas appliquer de seconde transformation logarithmique par défaut. Conserver le non-imputé comme source de référence pour la découverte. Les fichiers imputés par les auteurs servent d'abord à la description et à la reproduction. Pour une estimation prospective de performance, refaire dans les partitions d'apprentissage les étapes estimées à partir des données quand les sources le permettent ; sinon décrire les limites de l'imputation préexistante, notamment en validation.

### Associations pronostiques

Examiner chaque protéine en variable continue, avec effet rapporté par unité interprétable, par exemple par écart-type. Utiliser un Cox univarié pour un premier inventaire, puis un modèle protéine + âge + ELN pour les associations ajustées. Corriger les tests multiples par Benjamini-Hochberg, avec seuil de FDR préspécifié à 5 %, rapporter les tailles d'effet, intervalles et échecs, et vérifier l'hypothèse des risques proportionnels pour les résultats approfondis.

Les résultats sont des associations, sans interprétation causale de type « protecteur » ou « cause de la maladie ». Une absence de résultat à FDR 5 % reste un résultat scientifique possible. Éviter de multiplier les seuils et les sous-groupes jusqu'à obtenir une significativité.

Une sélection utilisant la survie devra être refaite dans chaque partition d'apprentissage si elle alimente un modèle prédictif. La liste exploratoire calculée sur tous les patients ne sera pas réutilisée comme présélection fixe dans une validation croisée annoncée indépendante.

### Modèles à comparer

| Modèle | Rôle |
| --- | --- |
| Kaplan-Meier global | Référence de probabilité de survie sans prédicteurs |
| Cox avec âge et ELN | Référence clinique, adaptée aux variables effectivement disponibles |
| Cox Elastic Net sur protéines | Modèle protéomique principal régularisé |
| Cox âge + ELN + protéines | Test de la valeur ajoutée de la protéomique |
| Cox sur un petit ensemble de scores de voies | Extension interprétable si le temps le permet |

L'Elastic Net est une première approche adaptée à de nombreuses variables corrélées et peu de décès. Définir une petite grille de pénalisation et favoriser la parcimonie. Fixer la politique de pénalisation des variables cliniques dans le modèle combiné. Un comparateur non linéaire, tel qu'une forêt de survie, pourra être ajouté après stabilisation du protocole ; il n'est pas indispensable pour un bon mémoire.

Avec seulement 67 décès dans la cohorte de développement, la complexité du modèle et l'étendue de la recherche d'hyperparamètres doivent rester limitées. Le nombre de variables sélectionnées ne constitue pas à lui seul une preuve de fiabilité.

### Validation et métriques

Développer sur Data S1 avec une validation croisée imbriquée, par exemple cinq partitions externes répétées et trois partitions internes, en répartissant les événements. Fixer les partitions et les réutiliser entre modèles. Les filtres appris, l'imputation, la standardisation, la sélection et les hyperparamètres doivent être estimés sans accès à la partition évaluée.

Évaluer le classement du risque par un C-index tenant compte de la censure, les probabilités par le score de Brier à des horizons définis et la calibration à ces horizons. Compléter par un Brier intégré sur une période où le suivi permet l'estimation. Rapporter les différences entre modèles et leur incertitude ; ne pas traiter les partitions répétées comme des observations indépendantes pour fabriquer des intervalles trop étroits.

Avant d'appliquer le modèle final à Data S3, établir un protocole de correspondance des protéines et de transformation des mesures compatible avec leur différence de technique. Un centrage-standardisation appris sur les intensités de Data S1 ne peut pas être supposé valable pour les rapports SILAC de Data S3. Une transformation fondée sur des rangs ou des rapports internes à chaque échantillon pourrait être étudiée comme option, avec justification et évaluation internes. Ne pas normaliser ensemble les deux cohortes ni utiliser les résultats de survie de Data S3 pour choisir cette stratégie.

Le schéma de correspondance peut être vérifié à partir des métadonnées de Data S3 avant le test ; toute adaptation statistique sur ses patients doit être identifiée comme telle. Si la compatibilité ne peut pas être établie, limiter les conclusions à la validation interne et à une réplication d'associations, plutôt que présenter une validation externe artificielle.

La cohorte Data S3 sera évaluée avec une procédure figée, sans tuning sur ses résultats. Une recalibration ultérieure, si nécessaire, devra être présentée séparément de la validation initiale. Choisir les horizons dans le support commun du suivi pour les métriques pondérées par la censure. Les résultats à très long terme seront peu informatifs si le nombre à risque est faible.

L'article a déjà découvert et évalué sa signature sur ces mêmes cohortes. Son utilisation constitue une reproduction ou un comparateur informé par la littérature, pas une découverte indépendante. Le projet pourra néanmoins tester une nouvelle procédure de prédiction de survie sur des partitions explicitement définies.

### Interprétation et robustesse

Étudier la fréquence de sélection et le signe des coefficients dans les rééchantillonnages. Examiner les voies biologiques et le signal mitochondrial, avec correction des tests multiples et un univers de référence correspondant aux protéines réellement analysées. Comparer plusieurs choix raisonnables de filtrage et de traitement des valeurs manquantes, sans choisir ces options sur les performances externes.

Des protéines corrélées peuvent se substituer dans le modèle : leur instabilité individuelle peut coexister avec une voie biologique stable. Une signature utile sera jugée sur sa stabilité, ses performances hors apprentissage, sa calibration et sa disponibilité technique, pas seulement sur ses p-values.

## 6. Préparation du rendez-vous de la semaine prochaine

Objectif : présenter un projet bien défini et les vérifications nécessaires, sans chercher à livrer déjà un modèle final.

1. Une page résumant le papier : question, cohortes, techniques, cinq sous-types, résultat Mito-AML, et différence entre classification et survie.
2. Une fiche de données : effectifs, décès/censure, variables disponibles, nombre de protéines, valeurs manquantes, différence entre cohortes et anomalies de source.
3. Un protocole d'une page : cible, moment de prédiction, trois comparaisons principales, validation et critères de performance.
4. Après validation du plan et correction du chargement, trois ou quatre figures : Kaplan-Meier global et par ELN avec effectifs à risque, qualité du protéome non imputé et PCA exploratoire. Si le temps est court, privilégier des figures exactes plutôt qu'une longue liste de protéines.
5. Une liste de questions pour le tuteur : place des variables cliniques ; horizons de survie ; attentes de nouveauté versus reproduction ; disponibilité et technique des futures cohortes ; accès aux annotations de sous-types ; modalités de validation externe ; contenu des 50 pages et durée de l'oral.

La proposition à défendre : « Je veux évaluer si la protéomique apporte une information pronostique au-delà de l'âge et d'ELN, avec une validation adaptée à la censure et à la petite taille des cohortes. »

## 7. Calendrier indicatif du semestre

À ajuster aux dates exactes de remise. La rédaction commence dès les premières semaines.

| Période | Travail principal | Livrable |
| --- | --- | --- |
| Avant le rendez-vous | Cadrage, lecture, inventaire et protocole | Note de cadrage et questions |
| Semaines 1-2 après cadrage | Chargement fiable, dictionnaire, qualité, censure | Données documentées et premières figures |
| Semaines 3-4 | Exploration et associations ajustées | Rapport exploratoire et limites |
| Semaines 5-7 | Références cliniques et Cox régularisés | Comparaison interne reproductible |
| Semaines 8-9 | Compatibilité des cohortes et procédure externe figée | Résultats de transportabilité ou limite documentée |
| Semaines 10-11 | Stabilité, voies biologiques, sensibilités | Interprétation et discussion |
| Semaines 12-14 | Finalisation du mémoire et répétitions | Mémoire, figures finales et oral |

Si de nouvelles données arrivent, leur rôle devra être fixé avant analyse de leurs résultats : développement supplémentaire, validation externe ou étude de transportabilité. Préserver une cohorte réellement tenue à l'écart est plus utile que tout concaténer immédiatement.

## 8. Proposition de structure du mémoire de 50 pages

Répartition indicative du corps du texte, à confirmer selon les règles sur bibliographie et annexes.

| Partie | Pages indicatives | Contenu |
| --- | ---: | --- |
| Introduction et question de recherche | 5 | Motivation, objectifs, hypothèses |
| Contexte scientifique et méthodologique | 8 | LAM, protéomique, papier, analyse de survie |
| Données et exploration | 6 | Cohortes, qualité, censure, transformations |
| Méthodes | 11 | Modèles, régularisation, validation, métriques |
| Résultats | 12 | Associations, prédiction, calibration, stabilité |
| Discussion | 6 | Valeur ajoutée, biais, transportabilité, limites |
| Conclusion et perspectives | 2 | Réponse à la question et travaux futurs |
| Total | 50 | Bibliographie et annexes selon consignes |

Le mémoire peut être réussi même si l'amélioration prédictive est faible ou absente : une comparaison rigoureuse et une explication des limites constituent un résultat. Éviter de promettre à l'avance une forte performance ou une découverte biologique nouvelle.

## 9. Sources méthodologiques consultées

- Article local : The proteogenomic subtypes of acute myleoid leukemia -main.pdf ; passages principaux et STAR Methods sur les patients, l'imputation, la survie et la classification.
- Données locales : Data S1 Discovery Cohort.xlsx, Data S3 Validation Cohort.xlsx, Study participants.xlsx.
- Ancien code relu avant suppression : run_analysis.py, explore_data.py et AML_EDA_Analysis.ipynb ; ancienne figure de qualité inspectée. Les constats ci-dessus constituent la trace de cet audit.
- Documentation officielle, modèles de Cox pénalisés : https://scikit-survival.readthedocs.io/en/stable/user_guide/coxnet.html
- Documentation officielle, évaluation des modèles de survie : https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html
- Documentation officielle, prévention des fuites de données : https://scikit-learn.org/stable/common_pitfalls.html
