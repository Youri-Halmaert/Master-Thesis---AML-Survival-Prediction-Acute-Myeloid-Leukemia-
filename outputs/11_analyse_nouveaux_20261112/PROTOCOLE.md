# Analyse prioritaire BeatAML et CPTAC — 12 novembre 2026

Protocole écrit avant le calcul des scores. Les étapes historiques Allemagne/Chine sont conservées.

## Population et cible

BeatAML : correspondance labId, diagnostic AML au prélèvement, initialDiagnosisSpecimen=1, durée overallSurvival strictement positive. Dead=1, Alive=0. Unknown avec durée positive est censuré au dernier suivi selon DataDictionary, avec indicateur lost_followup conservé pour analyse descriptive. Ne pas employer cette indicatrice comme prédicteur. Âge manquant imputé sur l'entraînement seulement. Classes ELN ambiguës conservées comme inconnues dans le modèle, séparées dans les résultats.

CPTAC : correspondance aliquots + plex avec Table5 vérifiée pour chaque mesure retenue. Les aliquots répétés dans un même plex dont le canal ne peut pas être attribué sans ambiguïté sont exclus (les deux mesures C3L-04761 dans le plex 8). Exclusion MS.Use=False et cas C3L-04764 explicitement identifié comme doublon de C3L-01201. Un prélèvement par cas : priorité moelle, puis moindre proportion manquante, puis ordre lexicographique. Aucune issue n'intervient dans cette sélection. POOL, Unshared Log Ratio, Mean, Median et StdDev ne sont pas des observations retenues.

Les mesures dont les aliquots diffèrent entre TSV et Table5 sont également exclues (correspondance cas/plex conservée dans l'audit, sans la traiter comme correspondance exacte). Ceci concerne notamment C3L-05874 dans le plex 11 ; son prélèvement médullaire peut rester éligible.

Cible CPTAC PROVISOIRE, choix autorisé par l'utilisateur le 12 novembre : durée « Days to last contact or death », événement Status=Deceased, censure Status=Living. Exclusion des durées nulles/manquantes sans ajout d'epsilon. L'origine du temps et les divergences avec Death restent non résolues. Sensibilité : mêmes patients, même graine et mêmes plis (l'événement ne change pas), durée Death pour les décédés et première durée pour les vivants, à condition que l'alternative soit positive et disponible. Les modèles clinique et PCA combinée sont réentraînés pour cette sensibilité. Elle illustre l'effet du codage, ne valide aucune des deux constructions et ne sert pas à choisir la meilleure cible.

Durées converties en mois par division par 30,4375. Aucun nouveau log, aucune correction de lot globale. Les transformations déjà présentes dans les sources restent une limite, ainsi que les différences ELN et de population. Aucune interprétation causale ou décision thérapeutique.

## Validation et modèles

Une validation imbriquée : 5 plis externes, 3 internes, stratifiés sur l'événement. Graine 20261112. Mêmes plis pour tous les modèles d'une cohorte, tous les patients restent indépendants après sélection du prélèvement. Pas de validation externe. Une répétition pour cette première analyse, analogue au volet 06 historique ; les 26 variantes chinoises 06–08 et les deux protéines cibles ne sont pas reproduites dans cette phase.

Dans chaque apprentissage, protéines avec au moins 80 % de valeurs observées, médiane d'apprentissage pour les manquants, exclusion des constantes, z-score d'apprentissage. Aucun filtre univarié basé sur la survie. PCA apprise sur l'entraînement, 5 ou 15 composantes. Les variables cliniques sont âge, sexe, ELN Intermediate/Adverse/inconnu et indicatrice d'âge manquant. Âge imputé par médiane d'apprentissage ; z-score clinique appris sur l'entraînement.

- Kaplan–Meier d'apprentissage : risque constant, probabilités à 12/24 mois.
- Cox clinique ridge : alpha 10, 1, 0,1.
- Cox elastic net protéomique et combiné : l1_ratio=0,5 ; fractions de pénalité maximale 1, 0,5, 0,2, 0,1. Toutes les variables sont pénalisées, y compris la clinique dans le modèle combiné, contrairement au modèle historique à clinique non pénalisée. Cela stabilise les indicatrices rares ; différence explicitement conservée.
- PCA + Cox, protéomique et combiné : 5/15 composantes, alpha 10/1.
- Random Survival Forest, protéomique et combiné : 200 arbres, feuilles minimales 15/5, max_features=sqrt.

Choix : moyenne du C-index Uno à 36 mois des trois plis internes. Les trois scores doivent être valides ; égalités résolues par l'ordre de grille, plus régularisé en premier. ConvergenceWarning et RuntimeWarning rejettent l'ajustement ; aucun modèle de remplacement silencieux. Coxnet : 10 000 itérations, tolérance 1e-6, chemin progressif jusqu'à la fraction demandée.

## Évaluation

Harrell, Uno à 36 mois, Brier à 12/24 mois ; IPCW estimé sur l'entraînement seulement. Pour Uno/Brier, censure administrative à 48 mois comme dans les anciennes analyses. Vérification du support ; toute métrique non estimable est exportée comme manquante avec une raison. Harrell utilise les durées complètes. Moyennes des plis pour le tableau principal.

Sous-groupes : ELN (libellés originaux), sexe, âge <40 / 40–59 / >=60, âge inconnu si présent. Même modèle global évalué dans chaque sous-groupe, aucun modèle entraîné séparément. Ne pas mélanger directement des scores de risque de différents plis. C-index sous-groupe obtenu en additionnant concordances et paires comparables à l'intérieur de chaque pli seulement. Le dénominateur et le nombre de plis estimables sont exportés. Intervalle de confiance conditionnel à 95 % : 300 bootstrap des patients à l'intérieur des plis, modèles figés. Ces intervalles ne couvrent pas l'incertitude du réentraînement. Sous-groupes <20 patients ou <5 événements explicitement signalés ; zéro paire comparable donne une valeur non estimable.

Descriptions : effectifs, valeurs manquantes, Kaplan–Meier par ELN/sexe/âge, médiane de suivi par reverse Kaplan–Meier, PCA descriptive et contrôle de la source sang/moelle pour CPTAC. La PCA descriptive utilise tous les patients et ne sert jamais aux prédictions évaluées.

Restitution : sources et empreintes, décisions de population, correspondances échantillons, partitions externes/internes, choix d'hyperparamètres, erreurs, métriques, prédictions hors entraînement et figures. Ne pas sélectionner un « gagnant » puis annoncer son score comme validation indépendante.
