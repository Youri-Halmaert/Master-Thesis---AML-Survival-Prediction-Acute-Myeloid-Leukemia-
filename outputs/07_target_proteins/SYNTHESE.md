# Clinical + Target proteins

Deux panels de protéines cités dans l’article, ajoutés à âge, sexe, ELN et origine de cohorte. 252 patients allemands regroupés ; mêmes cinq partitions externes et quinze partitions internes que l’étape 06.

- **Target proteins — Mito panel — 5 proteins** : CYRIB (FAM49B dans les fichiers), CSK, NUP88, TPR, MRPL19. Panel réduit de la figure 4D, et non la signature complète de 31 protéines.
- **Target proteins — Therapeutic targets — BCL2/CD47** : deux cibles thérapeutiques nommées dans l’article. Ces modèles prédisent OS/CR1 enregistrés ; ils ne prédisent pas une réponse à venetoclax ou à un traitement anti-CD47.

Toutes les protéines ont une accession UniProt commune vérifiée entre les cohortes. Les cinq marqueurs Mito ne sont pas tous des cibles thérapeutiques : Target proteins est ici le nom de catégorie analytique.

## Comparaison interne

Moyennes des cinq plis. Plus haut est meilleur pour C-index/AUC ; plus bas pour Brier. Toutes les lignes de ce tableau incluent la clinique et l’indicatrice de cohorte.

| Catégorie et modèle | C-index survie | Brier survie 24 mois | AUC CR1 | Brier CR1 |
|---|---:|---:|---:|---:|
| Clinical + cohort | 0.658 | 0.202 | 0.760 | 0.149 |
| All proteins · linear | 0.662 | 0.233 | 0.586 | 0.183 |
| All proteins · PCA | 0.683 | 0.196 | 0.734 | 0.154 |
| All proteins · forest | 0.630 | 0.212 | 0.572 | 0.175 |
| Target proteins · Mito-5 · Linéaire | 0.660 | 0.204 | 0.756 | 0.147 |
| Target proteins · Mito-5 · PCA | 0.666 | 0.201 | 0.760 | 0.149 |
| Target proteins · Mito-5 · Forêt | 0.670 | 0.208 | 0.699 | 0.159 |
| Target proteins · BCL2/CD47 · Linéaire | 0.664 | 0.200 | 0.749 | 0.151 |
| Target proteins · BCL2/CD47 · PCA | 0.663 | 0.201 | 0.758 | 0.148 |
| Target proteins · BCL2/CD47 · Forêt | 0.674 | 0.201 | 0.723 | 0.153 |

![Comparaison](figures/comparison.png)

## Résultats descriptifs

- Survie : meilleure moyenne parmi les nouveaux panels pour **Target proteins · BCL2/CD47 · Forêt**, uno_cindex_36 = 0.674, contre 0.658 pour la clinique. Ce classement après comparaison de plusieurs modèles est descriptif, pas une preuve de supériorité.
- Rémission : meilleure moyenne parmi les nouveaux panels pour **Target proteins · Mito-5 · Linéaire**, brier = 0.147, contre 0.149 pour la clinique. Ce classement après comparaison de plusieurs modèles est descriptif, pas une preuve de supériorité.

0 échecs numériques internes enregistrés. Les candidats retenus ont réussi les trois plis internes.

## Interprétation et limites

- Les protéines Mito ont été sélectionnées et interprétées par l’article sur ces mêmes cohortes. Une liste fixée avant les nouveaux scores ne rend donc pas cette analyse indépendante de la sélection publiée.
- Le panel Mito servait à classer Mito/non-Mito dans l’article. Il est testé ici sur deux autres critères, survie et CR1.
- Aucune validation externe indépendante ne reste après regroupement. Les scores séparés par cohorte sont exportés ; la rémission dans l’ancienne validation comporte seulement cinq non-rémissions.
- PCA porte uniquement sur les protéines du panel. Conserver les 2 ou 5 composantes correspond à une rotation sans réduction de dimension. Cox PCA pénalise aussi la clinique, contrairement au Cox Elastic Net combiné : une différence de score ne peut pas être attribuée aux seules protéines.
- La référence clinique est un Cox en survie et une logistique en CR1. Il n’y a pas de forêt clinique seule dans cette comparaison : un écart forêt ciblée versus référence clinique peut aussi dépendre de la famille de modèle.
- Normalisation par cohorte sur l’entraînement seulement ; l’imputation publiée sur les cohortes entières et l’hétérogénéité des technologies restent des limites.
- SHAP décrit les modèles hors apprentissage : exact pour les prédicteurs linéaires, Monte Carlo à 32 chemins pour les forêts. Tous les prédicteurs sont individuels ici (2 ou 5 protéines + clinique). Les erreurs Monte Carlo sont enregistrées et l’additivité est contrôlée. Ce ne sont pas des effets causaux.

## Fichiers

- `target_proteins.csv` : liste, synonymes, accessions et origine dans l’article.
- `comparison_summary.csv`, `comparison_folds.csv`, `paired_differences.csv` : scores et comparaisons appariées.
- `predictions.csv`, `audit_partitions.json`, `verification.json` : prédictions hors entraînement et contrôles.
- `choices.csv`, `tuning.csv`, `failures.csv`, `pca_variance.csv` : réglages et variance PCA.
- `shap_summary.csv`, `shap_checks.csv`, `shap_*.npz` : explications globales et locales.
- `fold_*.joblib` : modèles et prétraitements des cinq plis.

Source : article local The proteogenomic subtypes of acute myeloid leukemia, figure 4D (page PDF 10), résumé/introduction, résultats sur CD47 et STAR Methods. Synonyme CYRIB/FAM49B : https://www.ncbi.nlm.nih.gov/gene/51571.
