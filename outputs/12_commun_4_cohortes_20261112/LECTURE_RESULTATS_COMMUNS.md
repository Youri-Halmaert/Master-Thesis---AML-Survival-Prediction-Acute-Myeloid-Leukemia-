# Ce que l'analyse commune permet de dire au tuteur

Le panel contient **3 597 symboles de gènes communs** et couvre **912 patients, dont 403 décès**. La correspondance est fondée sur des annotations uniques : elle ne garantit pas que les mêmes isoformes ou peptides ont été mesurés partout. Les modèles ont été évalués séparément, après regroupement, puis en laissant une étude entière hors de l'entraînement.

## Le regroupement n'améliore pas systématiquement les résultats

Pour le modèle PCA + Cox combinant clinique et protéines, les C-index de Harrell moyens sont :

| Cohorte évaluée | Entraînement séparé | Entraînement regroupé |
|---|---:|---:|
| Allemagne | 0,663 | 0,666 |
| Chine | 0,681 | 0,700 |
| BeatAML | 0,783 | 0,746 |
| CPTAC | 0,648 | 0,615 |

Le regroupement semble donc peu changer l'Allemagne, améliorer légèrement la Chine, et dégrader les scores des deux nouveaux ensembles. Ce sont des comparaisons descriptives : les partitions diffèrent entre expériences et une seule répétition a été réalisée. Ces écarts ne prouvent pas une différence statistique.

Le Brier à 24 mois du modèle combiné passe de 0,159 à 0,180 dans BeatAML et de 0,176 à 0,233 dans CPTAC (plus faible est meilleur). Le risque de base commun et les différences entre populations peuvent contribuer à ces résultats ; cette expérience ne permet pas d'en attribuer la cause. Le regroupement n'est donc pas automatiquement préférable au modèle propre à une étude.

## La référence clinique reste essentielle

Sur le même panel, en analyse séparée, le C-index de Harrell clinique est de 0,662 en Allemagne et 0,695 en Chine : les protéines ne montrent pas un avantage systématique. Dans BeatAML et CPTAC, le modèle combiné a des scores descriptivement supérieurs au clinique (0,783 contre 0,760 et 0,648 contre 0,614).

Le Cox clinique regroupé a échoué au troisième pli externe par débordement numérique. Sa moyenne globale n'est pas publiée, et les sous-groupes de ce modèle incomplet sont exclus. Les quatre plis réussis sont conservés dans les fichiers de résultats pour audit. Le modèle combiné a terminé les cinq plis ; on ne peut toutefois pas en déduire une supériorité sur la référence clinique regroupée incomplète.

## Ce que signifie le transfert

Les expériences « transfert » entraînent le modèle sur trois études et le testent sur la quatrième. Elles normalisent cependant les protéines de la nouvelle plateforme à l'aide de l'ensemble des protéomes cibles, sans utiliser les décès ni les durées. Il s'agit d'une **adaptation transductive**, pas d'une prédiction prospective pour un patient isolé. Les scores sont dans SYNTHESE_COMMUNE.md et le notebook.

Le C-index est présenté pour ce transfert ; les probabilités de survie et scores Brier ne sont pas revendiqués comme transportables. Les performances doivent rester détaillées par cohorte et par groupe ELN, sexe et âge. Les intervalles de sous-groupes sont conditionnels aux modèles entraînés et souvent larges.

## Réserve CPTAC et prochaines décisions

La cible principale CPTAC utilise « Days to last contact or death » avec le statut vital. Le point de départ du temps reste non confirmé. Dans l'analyse prioritaire des nouveaux ensembles, remplacer la durée des décédés par « Death » réduit l'écart clinique/combiné et inverse leur classement selon le Brier. La présente analyse commune conserve la cible principale provisoire ; elle ne résout pas cette ambiguïté et ne répète pas la sensibilité sur toutes les expériences regroupées.

Pour la réunion : présenter d'abord les deux nouvelles cohortes et cette sensibilité, puis le panel commun et l'absence de gain uniforme du regroupement. Les étapes méthodologiques suivantes sont la clarification des temps CPTAC, la stabilité sur plusieurs répétitions, l'examen des hypothèses de Cox et d'un risque de base propre à chaque étude. Les deux protéines proposées et la sélection biologique personnelle restent pour le travail ultérieur prévu par le tuteur.
