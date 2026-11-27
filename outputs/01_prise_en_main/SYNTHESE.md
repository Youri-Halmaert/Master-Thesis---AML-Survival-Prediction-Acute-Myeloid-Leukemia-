# Première prise en main : cohorte de découverte

## Cohorte et survie

- 177 patients, 67 décès observés et 110 observations censurées.
- Âge médian : 58.4 ans.
- Médiane de survie Kaplan-Meier : Non atteinte pendant le suivi.
- Médiane de suivi Kaplan-Meier inversé : 41.0 mois.
- Survie à 12 mois : 75.8 % (IC 95 % : 68.6-81.6 %), 120 patients à risque juste avant ce temps.
- Survie à 24 mois : 65.9 % (IC 95 % : 58.1-72.7 %), 92 patients à risque juste avant ce temps.
- Survie à 36 mois : 62.3 % (IC 95 % : 54.1-69.5 %), 59 patients à risque juste avant ce temps.
- Survie à 60 mois : 53.1 % (IC 95 % : 43.5-61.8 %), 26 patients à risque juste avant ce temps.

## Protéome et qualité

- Non imputé : 6536 groupes protéiques x 177 patients.
- Imputé publié : 5207 groupes protéiques x 177 patients.
- Valeurs manquantes avant imputation : 14.99 %.
- Groupes sans mesure observée : 6.
- Groupes sans symbole de gène : 14.
- Patients à plus de 50 % de mesures manquantes : F86, F11, F132. Ils sont signalés, sans exclusion automatique.
- 184 groupes du fichier imputé ont plus de 20 % d'absences dans le non-imputé : le filtrage publié doit être clarifié.
- PCA descriptive : 5023 groupes, imputation médiane et standardisation explicites.
- Variance expliquée : PC1 = 13.06 %, PC2 = 7.81 %.
- Appariement par identifiant vérifié ; F103 conservé ; annotations exclues des colonnes de patients.

## Points à discuter

- Définition de FLT3ITD VAF versus ratio allélique : plusieurs valeurs dépassent 1.
- Réconciliation entre les lignes du classeur et les 6 522 protéines annoncées dans le papier.
- Absences conditionnelles de RFS et FLT3-ITD ; pas d'imputation automatique des données cliniques.
- Interprétation des sessions d'acquisition dans la structure exploratoire.
- Qualité des trois patients très incomplets et politique de sensibilité avant modélisation.
- Choix des horizons et du protocole de comparaison âge + ELN / protéines / modèle combiné.

## Limites et prochaine étape

Les courbes par ELN sont descriptives et non ajustées. La PCA n'est pas une preuve de sous-types ni de valeur pronostique. Aucune performance prédictive n'est estimée. La cohorte de validation n'est pas analysée.

La prochaine étape sera l'analyse des associations pronostiques avec correction des tests multiples, après examen de ces contrôles et validation du protocole.

## Sources et méthodes

- Data S1 Discovery Cohort.xlsx : Clinical Characteristics, Unimputed Proteome, Imputed Proteome.
- Jayavelu et al., Cancer Cell (2022), DOI : https://doi.org/10.1016/j.ccell.2022.02.006.
- Survie et intervalles : https://lifelines.readthedocs.io/en/stable/fitters/univariate/KaplanMeierFitter.html.
- Prévention des fuites lors de la future modélisation : https://scikit-learn.org/stable/common_pitfalls.html.
