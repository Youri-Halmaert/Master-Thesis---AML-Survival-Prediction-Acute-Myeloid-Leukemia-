# Chantier 4 — résultats livrés le 19 novembre 2026

Le classeur Comparaison_separe_regroupe.xlsx contient les synthèses, les comparaisons par cohorte, les effectifs, les matrices de confusion et le protocole. Chaque étude pèse 25 % dans les synthèses. Les modèles ne sont pas classés « Top » : leur intérêt dépend de la métrique et de l'horizon.

912 patients, 403 décès et 3 597 protéines communes. Onze variantes sont comparées sur les mêmes patients de test : entraînement séparé dans chaque cohorte versus entraînement regroupé. Validation imbriquée à cinq plis externes et trois internes. Les deux découpages sont dérivés des mêmes courbes de survie.

## Résultat principal

Le regroupement ne produit pas de gain général. Clinique + protéome Cox Elastic Net améliore Brier et AUC moyens aux quatre horizons. À 24 mois, le Brier passe de 0,213 à 0,201 et l'AUC de 0,716 à 0,766. Ces gains moyens ne valent pas pour chaque cohorte : BeatAML se dégrade aux horizons courts, et la Chine perd légèrement en AUC à 24 mois. Le modèle clinique + PCA se dégrade en Brier aux quatre horizons et en AUC à 12/18/24 mois.

L'exactitude équilibrée moyenne augmente pour 10/11 variantes avec trois classes, contre 5/11 avec cinq classes. Pour clinique + protéome Elastic Net : 40,3 % → 45,8 % à trois classes ; 24,3 % → 26,5 % à cinq classes. Les niveaux bruts des deux tâches ne sont pas directement comparables. Les scores multiclasses portent sur 685 patients ; les 227 censurés avant 24 mois ont une classe indéterminée. Ces scores ne corrigent pas le biais lié à cette exclusion.

Ces observations sont exploratoires : une répétition, pas de test de significativité ni de validation sur une étude indépendante. Le codage de la durée de CPTAC reste provisoire. Mito-5 n'est pas reproduit : FAM49B/CYRIB est absent du panel commun.

## Données et traçabilité

- proteome_fusionne.csv : lignes patients, colonnes protéines ; identifiant patient_id.
- clinique_et_partitions.csv : clinique, temps, événement, cohorte, plateforme et numéro de pli ; même index patient.
- donnees_fusionnees.joblib : données et partitions au format Python.
- predictions.csv et predictions_classes.csv : prédictions hors entraînement individuelles pour les deux stratégies et découpages.
- metrics_par_pli.csv, comparaisons et matrices_confusion.csv : résultats détaillés.
- Sous-dossiers Allemagne, Chine, BeatAML, CPTAC et Regroupe : checkpoints des cinq plis, paramètres choisis, partitions et résultats ; ils ne contiennent pas d'estimateurs entraînés à déployer.
- manifest.json : empreintes des entrées et du code, grilles et paramètres du protocole.
- verification*.json : contrôles. Aucun échec externe ni de métrique. 28 incidents numériques internes consignés et candidats concernés exclus. Les 1 760 couples Brier/AUC sont reproduits indépendamment à moins de 5×10⁻¹⁶.

pooled_analysis.py reproduit le calcul avec l'environnement Python du projet ; summarize_pooled.py agrège les résultats ; build_pooled.mjs génère le classeur avec le runtime Artifact Tool. Le script de calcul reprend les checkpoints uniquement à code et manifeste inchangés. PROTOCOLE.md détaille les conventions ; SYNTHESE_CHANTIER_4.md reprend les tableaux en texte.
