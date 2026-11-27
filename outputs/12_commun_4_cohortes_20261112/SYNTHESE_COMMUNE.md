# Protéines communes et analyse des quatre ensembles

12 novembre 2026. Cette étape complète l’analyse prioritaire BeatAML/CPTAC. Le choix de durée CPTAC reste provisoire et affecte toutes les analyses qui l’incluent.

## Panel commun

**3 597 symboles de gènes communs**, sans correction automatique d’alias et avec exclusions des annotations ambiguës. Le panel allemand exige la présence dans découverte ET validation, avec la correspondance UniProt déjà documentée dans le projet. On compare donc des mesures associées aux mêmes gènes ; l’identité exacte des isoformes/peptides n’est pas garantie.

| cohort | patients | events | common_features | missing_pct | all_missing_features |
| --- | --- | --- | --- | --- | --- |
| Allemagne | 252 | 98 | 3597 | 0.000 | 0 |
| Chine | 374 | 131 | 3597 | 0.000 | 0 |
| BeatAML | 127 | 70 | 3597 | 0.178 | 0 |
| CPTAC | 159 | 104 | 3597 | 0.096 | 0 |

Total : **912 patients, 403 décès**. Les identifiants portent un préfixe de cohorte. La liste complète et les identifiants d’origine sont dans results/proteines_communes_correspondances.csv.

## Échelles de mesure

Les valeurs fournies sont sur des échelles différentes. La figure suivante est descriptive et utilise les données complètes ; elle ne sert pas aux prédictions évaluées. Le z-score réduit les différences de moyenne/dispersion, sans démontrer la disparition de tous les effets techniques.

![Échelles de mesure](results/figures/echelles_avant_apres.png)

## Trois expériences

1. Modèles séparés dans chaque étude, même panel de départ.
2. Modèle regroupé, entraîné avec des patients des quatre études et évalué sur de nouveaux patients des mêmes études.
3. Entraînement sur trois études et évaluation sur la quatrième. Pour rendre les mesures comparables, la normalisation de la plateforme cible utilise ses protéomes **sans leurs issues** : adaptation transductive déclarée, différente d’un déploiement sur un patient isolé.

Modèles : référence Kaplan–Meier, Cox clinique ridge, PCA + Cox protéines, PCA + Cox combiné. Les modèles restent exploratoires ; cette phase ne répète pas toutes les variantes ni les deux protéines cibles.

## Comparaison des stratégies

Le Cox clinique regroupé a échoué au pli externe 3 (débordement numérique). Ses moyennes globales et ses analyses de sous-groupes sont donc exclues : elles ne reposeraient que sur 4 plis sur 5. Les prédictions disponibles et les erreurs restent archivées. Aucun remplacement de paramètre après consultation des résultats de test.

C-index Harrell : moyenne des cinq plis pour les validations internes séparées/regroupées ; score du jeu cible complet pour le transfert. Les partitions des expériences séparées et regroupées diffèrent. Les écarts sont descriptifs, pas des tests appariés ni des preuves de supériorité.

| cohort | model | Regroupé | Séparé | Transfert adapté |
| --- | --- | --- | --- | --- |
| Allemagne | clinical | n.e. | 0.662 | 0.663 |
| Allemagne | pca_combined | 0.666 | 0.663 | 0.661 |
| BeatAML | clinical | n.e. | 0.760 | 0.717 |
| BeatAML | pca_combined | 0.746 | 0.783 | 0.725 |
| CPTAC | clinical | n.e. | 0.614 | 0.592 |
| CPTAC | pca_combined | 0.615 | 0.648 | 0.598 |
| Chine | clinical | n.e. | 0.695 | 0.703 |
| Chine | pca_combined | 0.700 | 0.681 | 0.709 |

![Comparaison des stratégies](results/figures/comparaison_strategies.png)

## Résultats du modèle regroupé, par étude

| cohort | model | patients | events | harrell | uno36 | brier12 | brier24 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Allemagne | clinical | 202 | 78 | n.e. | n.e. | n.e. | n.e. |
| Allemagne | null | 252 | 98 | 0.500 | 0.500 | 0.185 | 0.237 |
| Allemagne | pca_combined | 252 | 98 | 0.666 | 0.660 | 0.177 | 0.224 |
| Allemagne | pca_proteomic | 252 | 98 | 0.570 | 0.570 | 0.189 | 0.240 |
| BeatAML | clinical | 101 | 56 | n.e. | n.e. | n.e. | n.e. |
| BeatAML | null | 127 | 70 | 0.500 | 0.500 | 0.260 | 0.261 |
| BeatAML | pca_combined | 127 | 70 | 0.746 | 0.740 | 0.192 | 0.180 |
| BeatAML | pca_proteomic | 127 | 70 | 0.620 | 0.604 | 0.253 | 0.249 |
| CPTAC | clinical | 128 | 84 | n.e. | n.e. | n.e. | n.e. |
| CPTAC | null | 159 | 104 | 0.500 | 0.500 | 0.272 | 0.277 |
| CPTAC | pca_combined | 159 | 104 | 0.615 | 0.611 | 0.229 | 0.233 |
| CPTAC | pca_proteomic | 159 | 104 | 0.583 | 0.576 | 0.255 | 0.279 |
| Chine | clinical | 299 | 105 | n.e. | n.e. | n.e. | n.e. |
| Chine | null | 374 | 131 | 0.500 | 0.500 | 0.195 | 0.240 |
| Chine | pca_combined | 374 | 131 | 0.700 | 0.721 | 0.174 | 0.189 |
| Chine | pca_proteomic | 374 | 131 | 0.574 | 0.595 | 0.196 | 0.229 |

Les pondérations de censure pour Uno/Brier sont apprises sur les patients d’entraînement de la même étude. Les métriques de calibration et IPCW ne sont pas présentées pour le transfert, car transporter la distribution de censure et le risque de base vers une nouvelle étude demanderait des hypothèses supplémentaires.

## Groupes ELN dans le modèle regroupé

Le modèle global est évalué séparément par ELN dans chaque étude. Les comparaisons entre patients de différents plis sont exclues. Les intervalles bootstrap sont conditionnels aux modèles entraînés et ne mesurent pas toute l’incertitude du réentraînement. Tous les modèles et sous-groupes (ELN, sexe, âge) sont exportés dans results/resultats_par_sous_groupe.csv.

### Allemagne

| groupe | n | deces | harrell_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- |
| Adverse | 36 | 22 | 0.632 | 0.468 | 0.814 | False |
| Favorable | 106 | 29 | 0.698 | 0.587 | 0.795 | False |
| Intermediate | 109 | 47 | 0.571 | 0.482 | 0.656 | False |
| Missing | 1 | 0 | n.e. | n.e. | n.e. | True |

### Chine

| groupe | n | deces | harrell_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- |
| Adverse | 119 | 66 | 0.686 | 0.615 | 0.755 | False |
| Favorable | 186 | 37 | 0.630 | 0.516 | 0.735 | False |
| Intermediate | 69 | 28 | 0.643 | 0.509 | 0.767 | False |

### BeatAML

| groupe | n | deces | harrell_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- |
| Adverse | 46 | 30 | 0.756 | 0.631 | 0.879 | False |
| Favorable | 54 | 19 | 0.774 | 0.647 | 0.887 | False |
| FavorableOrIntermediate | 1 | 0 | n.e. | n.e. | n.e. | True |
| Intermediate | 25 | 20 | 0.654 | 0.471 | 0.844 | False |
| IntermediateOrAdverse | 1 | 1 | n.e. | n.e. | n.e. | True |

### CPTAC

| groupe | n | deces | harrell_intra_plis | IC95_bas_conditionnel | IC95_haut_conditionnel | petit_effectif |
| --- | --- | --- | --- | --- | --- | --- |
| Adverse | 62 | 37 | 0.653 | 0.541 | 0.751 | False |
| Favorable | 39 | 26 | 0.604 | 0.449 | 0.741 | False |
| Intermediate | 47 | 34 | 0.630 | 0.495 | 0.758 | False |
| Missing | 11 | 7 | 0.471 | 0.000 | 1.000 | True |

## Limites à conserver dans la présentation

- Cible CPTAC non validée ; aucun gain impliquant cette étude ne résout l’ambiguïté des temps.
- ELN natifs de versions différentes : libellés conservés, sans reclassification commune.
- Cohortes hétérogènes (âge, diagnostic, traitements, plateformes, prétraitements publiés). Les coefficients et le risque de base communs du Cox sont une hypothèse forte.
- Normalisation apprise dans chaque entraînement pour les études connues ; normalisation sur protéomes cibles sans issues uniquement dans le transfert déclaré.
- Une répétition de validation imbriquée et absence de test prospectif. Les intervalles conditionnels ne remplacent pas une étude de stabilité.
- L’intersection concerne les symboles de gènes : les noms anciens et les groupes ambigus sont volontairement exclus. La sélection biologique personnelle et les deux protéines cibles restent à traiter ultérieurement.

## Fichiers et reproduction

PROTOCOLE_COMMUN.md fixe les règles avant les scores. results/manifest.json et results/sources.json gardent les empreintes des sources et du code au lieu du calcul. Les checkpoints contiennent les partitions, transformations, modèles, paramètres et adaptations transductives. Les résultats individuels restent locaux.

Les chemins d’origine dans le manifeste documentent le lieu exact du calcul. Après déplacement du dossier, utiliser reproduce_fresh.py pour lancer une nouvelle reproduction dans results_reproduction, sans modifier les résultats archivés.