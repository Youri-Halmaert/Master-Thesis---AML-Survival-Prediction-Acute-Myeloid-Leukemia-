# Analyse chinoise — survie globale et survie sans événement

Analyse indépendante de l’Allemagne : 374 patients, 10 016 groupes protéiques, 131 événements OS et 171 événements EFS. Les durées sont en jours (validation du tuteur), converties en mois par division par 30,4375. Statuts interprétés selon le codage conventionnel 1=événement, 0=censure. Le fichier ne fournit pas de dictionnaire détaillé des événements EFS ; cette analyse secondaire conserve cette limite.

## Résultats de validation interne imbriquée

Cinq partitions externes de validation croisée, trois partitions internes pour régler la pénalisation. Âge, sexe et ELN 2017 dans la référence clinique. Cox clinique à faible pénalisation ridge ; Cox elastic net pour les protéines et le modèle combiné, avec covariables cliniques non pénalisées dans ce dernier. Sélection parcimonieuse selon le C-index Uno à 36 mois. Les 374 patients ont chacun une prédiction hors entraînement par modèle. Aucun jeu de validation externe chinois n’est disponible.

| Critère (moyenne des 5 partitions) | Clinique | Protéines | Combiné | Référence KM |
|---|---:|---:|---:|---:|
| OS — C-index Uno | 0.721 | 0.584 | 0.721 | 0.500 |
| OS — Brier 1 an | 0.172 | 0.208 | 0.172 | 0.193 |
| OS — Brier 2 ans | 0.191 | 0.238 | 0.191 | 0.235 |
| EFS — C-index Uno | 0.684 | 0.598 | 0.684 | 0.500 |
| EFS — Brier 1 an | 0.204 | 0.221 | 0.204 | 0.229 |
| EFS — Brier 2 ans | 0.214 | 0.231 | 0.214 | 0.252 |

Un C-index plus élevé est préférable ; un score de Brier plus faible est préférable. Le modèle KM n’utilise aucune caractéristique individuelle. Les scores OS et EFS répondent à des questions différentes.

## Apport des protéines et incertitude

- OS : différence combiné − clinique = +0.000, intervalle conditionnel à 95 % [+0.000 ; +0.000].
- EFS : différence combiné − clinique = -0.000, intervalle conditionnel à 95 % [-0.001 ; +0.000].

Les intervalles proviennent de 500 rééchantillonnages appariés au sein des partitions, sur des modèles et prédictions figés. Ils ne représentent pas toute l’incertitude du réentraînement, de la sélection ou du prétraitement initial. Les partitions partagent des patients d’entraînement. Ces intervalles ne suffisent donc pas à établir une supériorité clinique ; une validation indépendante reste nécessaire.

## Harmonisation et limites

- Valeurs fournies conservées sans nouveau logarithme. Standardisation z-score apprise uniquement dans chaque partition d’entraînement ; mêmes paramètres appliqués aux patients testés. Le fichier source contient déjà une correction des lots, effectuée sur la cohorte entière : la validation ne réévalue pas cette étape et peut rester optimiste pour un nouvel établissement.
- La matrice est complète, mais des valeurs exactement répétées sont fréquentes. Leurs fréquences sont exportées ; elles ne sont pas recodées arbitrairement en valeurs manquantes. Le détail du logarithme et de l’imputation initiaux n’a pas été confirmé dans les fichiers disponibles.
- Certains chemins à faible pénalisation peuvent rencontrer des erreurs numériques. La récupération prévue teste des préfixes plus courts ; seules les pénalités évaluables dans les trois partitions internes sont admissibles. Les échecs et les candidats admissibles sont exportés, sans remplacer une performance manquante par zéro.
- Budget numérique de 10 000 itérations, tolérance 1e-6, avec rejet des estimations non convergées. Une tentative initiale à 200 000 itérations est archivée, incomplète. Le budget a été révisé pour la faisabilité numérique, sans sélection sur les scores de validation ; toutes les partitions ont été recalculées. Le protocole allemand utilisait 200 000 itérations.
- Population conservée intégralement : 70 cas PML::RARA, des mineurs et plusieurs groupes de traitement. Les tableaux décrivent aussi les 234 adultes non-APL du groupe SOC ; aucun sous-groupe n’est choisi en fonction de son score. Ces différences de population empêchent une comparaison directe des scores avec l’Allemagne.
- Ni HSCT, ni traitement reçu, ni sous-type protéomique calculé sur la cohorte entière ne sont utilisés comme prédicteurs de référence. La greffe est une information postérieure potentielle.
- CR1 absente : aucun modèle de rémission ni aucune AUC CR1 chinoise ne sont calculés. L’EFS ne permet pas de reconstruire la rémission.
- Pas de validation externe chinoise. Les 75 Allemands, déjà évalués, ne deviennent pas un jeu indépendant pour choisir après coup une transformation chinoise. Aucun modèle allemand existant n’est modifié.

## Livrables et reproduction

`05_chine_survie.ipynb` présente les résultats exécutés. `OS/` et `EFS/` contiennent prédictions hors entraînement, scores par partition, calibration, intervalles conditionnels, stabilité des protéines, modèles finaux et contrôles. Les modèles finaux sont entraînés sur tous les patients ; leurs performances annoncées viennent uniquement de la validation croisée.

Calcul : `.venv/Scripts/python.exe scripts/run_china_validation.py`. Rapport : `.venv/Scripts/python.exe scripts/report_china_validation.py`. Notebook : `.venv/Scripts/python.exe scripts/execute_notebook.py --source 05_chine_survie.py`.

Source publique de la matrice : [Zenodo, Proteomic and phosphoproteomic profiling of AML](https://zenodo.org/records/14160480). Le dépôt décrit une matrice de 374 patients corrigée des lots. Son empreinte MD5 publiée correspond exactement au fichier local (contrôle dans `provenance.json`). Article associé : DOI 10.1182/blood.2024027692.
