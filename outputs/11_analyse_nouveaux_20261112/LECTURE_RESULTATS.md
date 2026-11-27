# Lecture des résultats pour la réunion

## 1. BeatAML : la clinique constitue déjà une référence solide

Sur 127 patients AML au diagnostic initial (70 décès), le C-index Uno moyen des cinq plis est de 0,760 pour Cox clinique et 0,770 pour PCA + Cox combiné. Le Brier à 24 mois passe de 0,168 à 0,162. Le gain observé est faible et ne démontre pas une valeur ajoutée reproductible des protéines. Les modèles protéomiques seuls et les forêts ne surpassent pas la référence clinique dans cette première analyse.

L’analyse par ELN nuance le score global. Pour PCA + Cox combiné, le C-index de Harrell calculé sur les paires à l’intérieur des plis est de 0,750 dans le groupe favorable, 0,723 dans le groupe intermédiaire et 0,664 dans le groupe adverse. Ce sont des métriques de sous-groupes, différentes de la moyenne globale Uno ci-dessus. Les intervalles conditionnels sont larges et se recouvrent : ne pas présenter l’ordre observé comme une différence démontrée entre groupes.

Pour le même modèle, le C-index est de 0,817 chez les femmes et 0,736 chez les hommes. Le groupe de moins de 40 ans contient seulement six décès ; son C-index de 0,591 a un intervalle très large. Chez les 60 ans ou plus, il est de 0,675. Ces constats décrivent cette cohorte et n’établissent ni un effet du sexe ni une interaction biologique avec l’âge.

## 2. CPTAC : les conclusions dépendent du choix de la durée

Après sélection des échantillons et retrait des durées nulles : 159 patients, 104 décès. Avec Days to last contact or death, le C-index Uno est de 0,621 pour Cox clinique et 0,647 pour PCA + Cox combiné ; le Brier à 24 mois est respectivement 0,180 et 0,174.

Avec la durée alternative Death chez les décédés, à patients et plis identiques, les C-index deviennent 0,655 et 0,660. Le Brier à 24 mois devient 0,174 pour Cox clinique contre 0,178 pour le modèle combiné. L’écart de discrimination diminue et le classement selon l’erreur probabiliste s’inverse. Cette sensibilité interdit de conclure à un gain fiable des protéines avant clarification de la cible. Elle ne permet pas de choisir le codage qui obtient le meilleur score.

Dans la construction principale provisoire, le C-index intra-plis de PCA + Cox combiné est de 0,704 (ELN favorable), 0,646 (intermédiaire) et 0,648 (adverse). Chez les moins de 40 ans, il est de 0,500, avec un intervalle conditionnel de 0,238 à 0,770 ; chez les 60 ans ou plus, il est de 0,573, avec un intervalle de 0,497 à 0,648. Les résultats globaux masquent donc une discrimination plus faible dans certains sous-groupes. Les groupes avec ELN manquant sont petits et ne permettent pas de conclusion précise.

Les scores par sexe du modèle combiné sont proches dans cette cohorte : 0,643 chez les femmes, 0,664 chez les hommes. Ces résultats ne reproduisent pas exactement le contraste observé dans BeatAML et n’autorisent pas à généraliser un effet du sexe.

## 3. Ce qui est vérifié et ce qui reste à faire

- Les prédictions de test sont hors entraînement. Les étapes de préparation apprises sur les données sont confinées à chaque entraînement.
- Les 95 évaluations modèle × pli ont passé les contrôles d’intégrité et la recalculation des métriques. Deux candidats internes BeatAML non convergés ont été rejetés ; les huit modèles finaux ont été évalués dans les cinq plis des deux cohortes.
- Les intervalles des sous-groupes sont conditionnels aux modèles ajustés ; une seule répétition de validation croisée a été réalisée. Ils ne capturent pas toute l’incertitude de l’apprentissage et ne constituent pas des tests de comparaison entre modèles.
- Les différences de populations, d’ELN, de prétraitements et de définitions de suivi empêchent une comparaison directe des scores entre études.
- Les hypothèses de risques proportionnels et la stabilité sur plusieurs répétitions restent à approfondir. Aucun déploiement clinique ni modèle final commun aux quatre cohortes n’est revendiqué.

Pour la suite : confirmer les durées CPTAC, évaluer la stabilité des comparaisons, puis harmoniser les protéines communes. Les deux protéines proposées et notre propre sélection biologique restent des travaux distincts à mener ensuite.
