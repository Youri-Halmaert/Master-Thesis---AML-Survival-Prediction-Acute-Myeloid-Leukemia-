# Comparaison des trois modèles au Cox ridge — Allemagne

252 patients, 98 décès. Les quatre modèles panel29 utilisent les mêmes 29 protéines et les mêmes 4 colonnes cliniques (âge, sexe, ELN intermédiaire, ELN adverse). Aucune indicatrice de cohorte comme prédicteur. Normalisation protéique par plateforme allemande conservée, apprise sur entraînement uniquement.

| Modèle | Uno36 ↑ | Harrell ↑ | Brier6 ↓ | Brier12 ↓ | Brier18 ↓ | Brier24 ↓ |
|---|---:|---:|---:|---:|---:|---:|
| Clinical + 29 proteins / Cox | 0.673 | 0.679 | 0.105 | 0.166 | 0.187 | 0.203 |
| Clinical + 29 proteins / Survival boosting | 0.662 | 0.672 | 0.103 | 0.165 | 0.193 | 0.210 |
| Clinical + 29 proteins / Cox Elastic Net | 0.670 | 0.677 | 0.103 | 0.163 | 0.186 | 0.201 |
| Clinical + 29 proteins / RSF | 0.662 | 0.671 | 0.103 | 0.166 | 0.191 | 0.206 |
| Clinical + PCA / Cox | 0.671 | 0.676 | 0.111 | 0.172 | 0.195 | 0.209 |
| Clinical + BCL2/CD47 / RSF | 0.665 | 0.673 | 0.104 | 0.161 | 0.181 | 0.205 |
| Clinical + pathways / RSF | 0.661 | 0.667 | 0.102 | 0.169 | 0.190 | 0.210 |
| Clinical + Mito-5 / RSF | 0.660 | 0.668 | 0.106 | 0.171 | 0.193 | 0.211 |
| Clinical / RSF | 0.651 | 0.664 | 0.102 | 0.170 | 0.192 | 0.214 |
| Clinical / Cox | 0.652 | 0.661 | 0.106 | 0.169 | 0.187 | 0.206 |

## Réglages et validation

Identiques partitions externes et internes archivées : 3 répétitions × 5 plis externes × 3 plis internes. Chaque famille est réglée séparément sur le Uno36 interne moyen, sans consultation des scores externes. Les entrées sont identiques ; Elastic Net peut donner un coefficient nul à certaines variables. Les grilles sont fixées dans PROTOCOLE.md et manifest.json avant calcul. Aucun élargissement des grilles après résultats.

Cox Elastic Net : mélange L1/L2 0.1/0.5/0.9, six fractions de alpha maximal propre à entraînement. Toutes les variables pénalisées. Boosting : perte Cox, arbres profondeur 1 ou 2, 100 ou 300 arbres, apprentissage 0.03 ou 0.1, feuille minimale 10, sous-échantillonnage 0.8. RSF : 200 arbres, huit configurations de feuille/profondeur/nombre de variables.

Les C-index sont calculés dans chaque pli ; les risques de modèles différents ne sont pas mélangés. Uno36 et Brier utilisent la censure apprise sur entraînement regroupé et une censure administrative à 48 mois, comme les références. Harrell conserve les durées complètes. Moyenne des 5 plis puis des 3 répétitions.

## Écarts descriptifs par rapport au Cox ridge panel29

- boosting : delta Uno36 -0.010416, delta Harrell -0.007550, delta Brier24 +0.007713.
- elastic_net : delta Uno36 -0.003131, delta Harrell -0.002217, delta Brier24 -0.001948.
- rsf : delta Uno36 -0.010426, delta Harrell -0.008339, delta Brier24 +0.003453.

Un delta positif est favorable pour les C-index, négatif pour Brier. Ces écarts ne sont pas des tests de supériorité. Les plis et répétitions sont dépendants. Choisir après coup la meilleure famille parmi ces résultats reste exploratoire.

## Limites et contrôles

Les références historiques hors panel29 incluent une indicatrice découverte/validation. Leur comparaison au panel29 ne mesure donc pas exclusivement un changement de méthode. Le fichier complet conserve aussi le Cox panel29 avec cohorte et le contrôle clinique sans cohorte. Les panels historiques ont en partie été sélectionnés sur ces cohortes ; les matrices publiées sont déjà imputées sur cohortes entières. Aucune nouvelle validation externe.

{
  "n": 252,
  "deaths": 98,
  "proteins": 29,
  "features": 33,
  "outer_evaluations": 45,
  "predictions": 2268,
  "same_outer_and_inner_splits": true,
  "all29_retained_in_preprocessing": true,
  "archived_cox_predictions_and_all_metrics_reproduced": true,
  "metrics_recomputed_from_oof_predictions": true,
  "one_prediction_per_patient_repeat_model": true,
  "numeric_failures": 0,
  "elapsed_seconds": 207.40599999999904
}

Les prédictions et les six métriques du Cox ridge précédent ont été reproduites dans chacun des 15 plis. Les 29 protéines restent présentes dans chaque prétraitement ; les matrices comptent 33 variables. Pour chaque famille, un patient a exactement une prédiction hors entraînement par répétition. Les métriques ont été recalculées à partir des prédictions sauvegardées en mémoire avant export.

## Fichiers

run_models.py : calcul reproductible. manifest.json : grilles, versions et empreintes. choices.csv : paramètres retenus. predictions.csv : prédictions hors apprentissage. metrics_par_pli.csv et scores_par_repetition.csv : scores détaillés. differences_appariees_vs_cox.csv : écarts appariés. Les modèles par pli et prétraitements sont conservés en checkpoints. Aucun modèle de déploiement appris sur les 252 patients.
