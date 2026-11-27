# Données de travail allemandes

Le classeur `Allemagne_decouverte_proteome_standardise.xlsx` est la nouvelle base de travail pour la cohorte de découverte : 177 patients et 5 207 groupes protéiques, issus de la feuille `Imputed Proteome` du classeur publié. Les sources restent inchangées.

- `Proteome standardise` : z-scores descriptifs par protéine, paramètres calculés sur les 177 patients. Moyenne zéro, écart-type population un (`ddof=0`). Valeurs non bornées. Les quatre premières colonnes sont des annotations, les trois suivantes des paramètres ; les autres colonnes sont les patients.
- `Proteome impute log2` : valeurs imputées publiées, conservées en log2, sans nouvelle imputation. Les quatre premières colonnes sont des annotations ; les autres sont les patients.
- `Clinique` : caractéristiques cliniques originales, dont sexe et CR1, appariées par ID aux colonnes protéomiques.
- `Methode` : définitions, provenance et limites d'utilisation.

Pour l'évaluation prédictive, partir de `Proteome impute log2` et ajuster le scaling sur chaque sous-ensemble d'apprentissage uniquement. Ne pas utiliser les z-scores globaux comme prétraitement d'une validation croisée. La présence de CR1 dans la table n'autorise pas son emploi comme prédicteur au diagnostic ; c'est une cible secondaire à définir.

Tous les patients sont présents, y compris F11, F86 et F132, exclus provisoirement des analyses précédentes. Les 75 patients de validation ne sont pas inclus et leurs rapports SILAC n'ont pas été harmonisés.

Les valeurs exportées sont statiques, avec une précision complète et un affichage à quatre décimales. Les notebooks précédents ne sont pas encore raccordés à ce classeur et leurs résultats restent ceux de l'ancien protocole.
