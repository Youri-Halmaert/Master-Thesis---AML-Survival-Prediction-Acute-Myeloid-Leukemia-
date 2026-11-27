# Cox clinique + 29 protéines — Allemagne

252 patients, 98 décès. Modèle principal : âge, sexe, ELN et 29 protéines individuelles, sans PCA ni indicatrice de cohorte. Cox ridge, toutes les variables pénalisées.

| Modèle | Uno36 ↑ | Harrell ↑ | Brier6 ↓ | Brier12 ↓ | Brier18 ↓ | Brier24 ↓ |
|---|---:|---:|---:|---:|---:|---:|
| Clinical + 29 proteins / Cox | 0.673 | 0.679 | 0.105 | 0.166 | 0.187 | 0.203 |
| Clinical + PCA / Cox | 0.671 | 0.676 | 0.111 | 0.172 | 0.195 | 0.209 |
| Clinical + BCL2/CD47 / RSF | 0.665 | 0.673 | 0.104 | 0.161 | 0.181 | 0.205 |
| Clinical + pathways / RSF | 0.661 | 0.667 | 0.102 | 0.169 | 0.190 | 0.210 |
| Clinical + Mito-5 / RSF | 0.660 | 0.668 | 0.106 | 0.171 | 0.193 | 0.211 |
| Clinical / RSF | 0.651 | 0.664 | 0.102 | 0.170 | 0.192 | 0.214 |
| Clinical / Cox | 0.652 | 0.661 | 0.106 | 0.169 | 0.187 | 0.206 |
| Clinical + cohort + 29 proteins / Cox | 0.678 | 0.683 | 0.106 | 0.167 | 0.185 | 0.199 |
| Clinical (age, sex, ELN) / Cox | 0.645 | 0.654 | 0.105 | 0.168 | 0.190 | 0.208 |

## Comparabilité

Les six références incluent cohort_validation (0 : découverte, 177 patients ; 1 : validation, 75 patients). Le modèle principal demandé ne la contient pas. La variante à 29 protéines avec cohorte et le contrôle clinique sans cohorte sont fournis pour comparer des modèles à ajustement identique. La normalisation protéique par plateforme allemande est conservée, même dans le modèle sans prédicteur de cohorte.

Mêmes partitions externes et internes que le protocole 08 : 3 répétitions × 5 plis externes × 3 plis internes. Alpha parmi 100, 10, 1, 0.1, 0.01, sélectionné uniquement par Uno36 interne. Les 29 protéines sont conservées dans chaque entraînement. Moyennes des scores des plis puis des répétitions. Le modèle principal possède 33 coefficients (âge, sexe, deux indicatrices ELN, 29 protéines).

## Résultats et limites

Le modèle principal atteint Uno36 0.672749 et Harrell 0.679254. Son écart Uno36 avec PCA/Cox est +0.001363, très faible descriptivement. Les quatre Brier sont inférieurs à ceux de PCA/Cox, mais les Brier 6/12/18 restent moins bons que le meilleur modèle historique correspondant.

À clinique identique sans cohorte, le passage du Cox clinique au Cox avec 29 protéines fait passer Uno36 de 0.644737 à 0.672749. Aucun test de supériorité statistique ni intervalle de confiance naïf sur plis dépendants.

Analyse exploratoire interne. La sélection bibliographique actuelle vient après plusieurs explorations ; une partie des anciens panels vient de publications sur ces mêmes cohortes. Les matrices publiées ont été imputées sur les cohortes entières. Aucun nouveau jeu externe ; le groupe allemand de validation participe ici au pool et aux plis. Les résultats ne prouvent pas une valeur causale ou une association indépendante de chaque protéine.

## Vérifications

{
  "n_patients": 252,
  "deaths": 98,
  "genes": 29,
  "outer_folds": 15,
  "predictions": 3024,
  "all29_retained_every_training": true,
  "historical_clinical_reproduced": true,
  "all_six_reference_rows_reproduced_at_3_decimals": true,
  "metrics_recomputed_from_predictions": true,
  "one_oof_prediction_per_patient_repeat_model": true,
  "failures": 0
}

Le Cox clinique historique a été reproduit sur les 15 plis : alpha, risques, probabilités à 12/24 mois et quatre métriques. Les six lignes de référence reproduisent exactement les valeurs fournies à trois décimales. Toutes les nouvelles métriques ont été recalculées à partir des prédictions hors apprentissage.

## Panel

FLT3, KMT2A, NPM1, RUNX1, CD34, IDH1, KIT, IDH2, CD33, BCL2, AKT1, NRAS, CBFB, MYH11, NUP98, MPO, MTOR, NFKB1, CD38, ETV6, BCR, KRAS, MAPK1, CD47, FAM49B, CSK, NUP88, TPR, MRPL19. FAM49B = CYRIB.

## Reproductibilité

run_cox29.py et PROTOCOLE.md décrivent le calcul. manifest.json contient les empreintes des sources et les versions. Les fichiers de prédictions, réglages, métriques par pli, coefficients pénalisés et modèles par pli sont conservés. Aucun modèle final sur les 252 patients destiné au déploiement.
