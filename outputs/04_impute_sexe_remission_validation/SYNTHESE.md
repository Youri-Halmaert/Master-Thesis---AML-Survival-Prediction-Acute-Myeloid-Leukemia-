# Protéome imputé, sexe, survie et rémission : résultats allemands

## Population et protocole

- Développement : 177 patients, 67 décès, 125 CR1 et 52 no CR1. Aucun patient retiré ; notamment F11, F86 et F132 sont conservés.
- 3 823 gènes communs avec annotations uniques et accession canonique commune, sélectionnés sans les issues de validation. Les groupes protéiques ne sont pas nécessairement identiques malgré cet appariement.
- Source : nouveau classeur, feuille Proteome impute log2. Les z-scores descriptifs globaux ne sont pas utilisés pour la validation croisée.
- Référence clinique : âge + sexe + ELN. Les données obtenues après traitement ne sont pas des prédicteurs.
- Validation interne imbriquée : 5 partitions externes et 3 internes, une répétition. Filtrage des constantes et scaling estimés sur chaque apprentissage. Les sept candidats historiques ne servent pas de présélection.
- Modèles de survie : Cox clinique avec faible ridge fixe ; Cox Elastic Net protéomique et combiné. Modèles de rémission : logistiques L2, seuil 0,5. Les pénalités logistiques touchent aussi la clinique dans le combiné.
- Rémission : statut CR1 publié, défini à 45 jours après le dernier cycle d'induction, pouvant inclure des cytopénies résiduelles. Ce n'est pas la probabilité de rémission à un horizon fixe depuis le diagnostic.

## Validation interne — moyennes des cinq partitions

### Survie

| Modèle | uno_cindex_36 | brier_12 | brier_24 |
| --- | --- | --- | --- |
| Clinique | 0.706 | 0.162 | 0.199 |
| Protéines | 0.562 | 0.211 | 0.250 |
| Combiné | 0.674 | 0.185 | 0.223 |
| Sans prédicteurs | 0.500 | 0.185 | 0.227 |

### Rémission

| Modèle | auc | brier | balanced_accuracy |
| --- | --- | --- | --- |
| Clinique | 0.743 | 0.186 | 0.563 |
| Protéines | 0.513 | 0.222 | 0.486 |
| Combiné | 0.514 | 0.221 | 0.486 |
| Sans prédicteurs | 0.500 | 0.207 | 0.500 |

Les partitions partagent des patients d'apprentissage : leurs moyennes sont descriptives et leur dispersion n'est pas un intervalle de confiance. Les scores entre survie et rémission ne mesurent pas la même tâche.

## Harmonisation et verrouillage

Une seule règle a été définie avant les scores externes : z-score par protéine dans chaque cohorte. Les 75 protéomes cibles fournissent leurs moyennes et écarts-types sans leurs issues. Les variables cliniques gardent les paramètres de découverte. Aucune transformation concurrente ni recalibration externe n'est évaluée.

Il s'agit d'une adaptation transductive à une cohorte, pas d'une validation sur un patient isolé. Elle retire aussi les différences biologiques moyennes et ne résout pas toute l'hétérogénéité LFQ/SILAC. La survie de base est transférée depuis la découverte.

- Modèles verrouillés : 2026-10-31T13:42:52.814988+00:00.
- Prédictions externes figées avant chargement des issues : 2026-10-31T20:18:57.776729+00:00.
- Modèle SHA-256 : `08f41f028d8ecdffa07fd02603926c591ae1cd331c76a5ffab4b988b511c2a4a`.
- Les descriptions et résultats publiés des cohortes étaient déjà connus ; aucune revendication d'étude prospective.

## Validation sur les 75 patients

31 décès ; 70 CR1 et 5 no CR1. Une valeur ELN manquante est remplacée par le mode de découverte (Intermediate). La version ELN cible reste à confirmer documentairement. Le patient de 17 ans est conservé comme dans le fichier source.

À 12 mois : 56 patients à risque, 3 censurés avant l'horizon. À 24 mois : 47 à risque, 3 censurés avant l'horizon. La censure est traitée par les méthodes de survie, sans fabriquer des labels vivants/morts pour les censures précoces.

### Survie

| Modèle | uno_cindex_36 | brier_12 | brier_24 |
| --- | --- | --- | --- |
| Clinique | 0.558 | 0.191 | 0.268 |
| Protéines | 0.564 | 0.173 | 0.238 |
| Combiné | 0.558 | 0.191 | 0.268 |
| Sans prédicteurs | 0.500 | 0.177 | 0.250 |

### Rémission

| Modèle | auc | brier | balanced_accuracy | sensitivity_CR1 | specificity_no_CR1 |
| --- | --- | --- | --- | --- | --- |
| Clinique | 0.336 | 0.097 | 0.500 | 1.000 | 0.000 |
| Protéines | 0.591 | 0.110 | 0.500 | 1.000 | 0.000 |
| Combiné | 0.591 | 0.109 | 0.500 | 1.000 | 0.000 |
| Sans prédicteurs | 0.500 | 0.114 | 0.500 | 1.000 | 0.000 |

### Différences combiné moins clinique : intervalles bootstrap à 95 %

| task | metric | low | high | n_bootstrap |
| --- | --- | --- | --- | --- |
| survival | uno_cindex_36 | 0.000 | 0.000 | 497 |
| survival | brier_12 | -0.000 | 0.000 | 497 |
| survival | brier_24 | -0.000 | -0.000 | 497 |
| remission | auc | -0.110 | 0.587 | 497 |
| remission | brier | -0.010 | 0.030 | 497 |

Pour le C-index et l'AUC, une différence positive favorise le combiné. Pour Brier, une différence négative favorise le combiné. Sur 500 tirages appariés, 497 sont exploitables : 3 tirages sans les deux classes de rémission ont été exclus des comparaisons appariées. Ces intervalles sont conditionnels aux modèles et au scaling cible fixés. Ils n'intègrent pas l'incertitude de l'apprentissage ou du scaling. Les tertiles de calibration, avec 25 patients chacun, restent exploratoires.

## Interprétation

- En validation interne, la référence clinique fait mieux en moyenne que les modèles protéomique et combiné, aussi bien pour la survie que pour la rémission avec les procédures testées.
- Le Cox combiné final retient **0 protéine** : la pénalisation choisie sur la découverte ramène le modèle à ses covariables cliniques. Son C-index externe est identique à celui de la référence clinique. Les écarts de Brier de l'ordre de 0,0001 proviennent des ajustements numériques/régularisations différents, et ne constituent pas un bénéfice des protéines.
- Le modèle protéomique seul a un Brier externe inférieur à la référence clinique, mais un classement des risques faible (C-index autour de 0,56). Cela n'établit pas une amélioration reproductible ; aucune nouvelle méthode n'a été choisie à partir de ce résultat.
- La validation CR1 ne contient que cinq non-rémissions. Au seuil prédéfini de 0,5, tous les modèles prédisent CR1 pour les 75 patients : sensibilité CR1 100 %, spécificité pour no CR1 0 %, exactitude équilibrée 50 %. L'exactitude brute de 93,3 % serait trompeuse.
- L'AUC du combiné pour CR1 est supérieure à celle du clinique en valeur ponctuelle, mais l'intervalle de leur différence inclut zéro et son Brier est moins bon. L'ajout des protéines n'a pas de bénéfice prédictif établi dans cette expérience.

La calibration externe, surtout à 24 mois pour la survie, est imparfaite. Ces modèles restent des expériences de recherche, sans validation d'une utilisation clinique individuelle.

## Limites et contrôles

- Imputation publiée sur l'ensemble des cohortes : cette étape ne peut pas être réestimée dans chaque partition.
- Cohorte de validation petite, plus ancienne et de composition ELN différente ; précision limitée, en particulier pour les non-rémissions.
- Absence de comparaison des transformations après observation des scores externes. Une amélioration n'est pas supposée acquise.
- Les métriques IPCW utilisent la censure estimée dans l'apprentissage, dont le transport à la validation est une hypothèse ; Harrell est aussi fourni à titre descriptif.
- 24 messages numériques ou d'échec enregistrés dans les grilles internes. Les réglages invalides sont exclus des choix ; les détails ne sont pas masqués.
- Vérification : empreintes et chronologie des verrous, absence de recouvrement des partitions, 708 prédictions internes et 300 externes par tâche, présence du sexe, bornes et monotonie des probabilités. Brier de rémission et concordance de Harrell revérifiés indépendamment.
- Reprise technique : un nom d'index perdu a interrompu l'export de la clinique après sauvegarde des prédictions et scores. La restitution a été reprise depuis ces prédictions immuables. Les scores antérieurs ont été revérifiés à 1e-12. Aucun modèle, paramètre, seuil ou scaling n'a été modifié.

Les sorties de l'ancien protocole restent inchangées. Les chiffres de cette étape ne doivent pas être comparés comme un effet isolé du sexe : population, imputation, ensemble de protéines et partitions ont aussi changé.
