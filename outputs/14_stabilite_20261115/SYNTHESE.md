# Stabilité de la sélection et survie dans les quatre cohortes

Dans BeatAML et CPTAC, la sélection de deux protéines au sein de chaque entraînement obtient un C-index Uno inférieur à celui de la clinique dans chacune des dix répétitions avec la durée principale. Pour le modèle regroupé clinique + cinq composantes protéomiques, un risque de base propre à chaque étude réduit le Brier à 24 mois de 0,181 à 0,172 dans BeatAML et de 0,229 à 0,192 dans CPTAC. Les deux expériences évaluent des modèles différents.

## 1. Répéter les partitions

Chaque patient est évalué une fois par répétition dans un pli de test. La première répétition reproduit les quatre métriques de chacun des 75 résultats de l’étape 13. Les neuf suivantes utilisent de nouvelles partitions stratifiées par plateforme et décès. Les deux définitions CPTAC utilisent les mêmes patients et partitions. Les deux protéines du panel exploratoire sont choisies à nouveau à chaque entraînement parmi les gènes admissibles. La pénalité ridge reste fixée à 10.

| cohorte | modele | delta_Uno | min_Uno | max_Uno | gains_sur_10 | delta_Brier24 |
|---|---|---|---|---|---|---|
| Allemagne | BCL2_CD47 | 0,003 | -0,005 | 0,012 | 6 | -0,000 |
| Allemagne | Selection | -0,011 | -0,050 | 0,018 | 3 | 0,005 |
| BeatAML | BCL2_CD47 | -0,008 | -0,032 | 0,006 | 2 | 0,006 |
| BeatAML | Selection | -0,024 | -0,042 | -0,002 | 0 | 0,014 |
| CPTAC | BCL2_CD47 | -0,007 | -0,032 | 0,008 | 3 | 0,002 |
| CPTAC | Selection | -0,028 | -0,055 | -0,006 | 0 | 0,018 |
| CPTAC_alternatif | BCL2_CD47 | -0,006 | -0,023 | 0,009 | 2 | 0,003 |
| CPTAC_alternatif | Selection | -0,005 | -0,027 | 0,035 | 3 | 0,003 |
| Chine | BCL2_CD47 | 0,001 | -0,004 | 0,005 | 6 | -0,003 |
| Chine | Selection | -0,024 | -0,032 | -0,018 | 0 | 0,012 |

Un delta Uno positif indique un meilleur classement. Un delta Brier négatif indique une erreur de prédiction plus faible. Min et max mesurent la sensibilité à la partition sur les mêmes patients. Les dix résultats se recouvrent et leur étendue ne constitue pas un intervalle de confiance.

![Écarts entre modèles](stabilite.png)

## 2. Examiner les protéines sélectionnées

| cohorte | gene | plis_sur_50 |
|---|---|---|
| Allemagne | CTSC | 19 |
| Allemagne | TBRG4 | 10 |
| Allemagne | TBL2 | 7 |
| BeatAML | S100B | 22 |
| BeatAML | CA2 | 21 |
| BeatAML | ZNF185 | 10 |
| CPTAC | BZW2 | 25 |
| CPTAC | ITGB7 | 11 |
| CPTAC | PSPH | 5 |
| CPTAC_alternatif | BZW2 | 40 |
| CPTAC_alternatif | NUDT16L1 | 9 |
| CPTAC_alternatif | ITGB7 | 5 |
| Chine | RPL22 | 13 |
| Chine | ARL6IP5 | 12 |
| Chine | CSK | 12 |

La fréquence compte les entraînements (50 par définition et par cohorte). Les patients se retrouvent dans plusieurs entraînements. Une protéine fréquente reste un candidat exploratoire.

## 3. Examiner les résultats dans chaque groupe ELN

Moyenne sur les dix répétitions du C-index de Harrell par groupe. Seules des paires de patients d’un même pli contribuent au score d’une répétition. Le tableau détaillé inclut aussi le sexe, l’âge, les effectifs, décès et paires pour chaque répétition.

| cohorte | groupe | BCL2_CD47 | Clinique | Selection |
|---|---|---|---|---|
| BeatAML | Adverse | 0,695 | 0,696 | 0,645 |
| BeatAML | Favorable | 0,765 | 0,785 | 0,760 |
| BeatAML | Intermediate | 0,687 | 0,708 | 0,660 |
| CPTAC | Adverse | 0,622 | 0,625 | 0,610 |
| CPTAC | Favorable | 0,610 | 0,615 | 0,547 |
| CPTAC | Intermediate | 0,592 | 0,618 | 0,571 |
| CPTAC_alternatif | Adverse | 0,639 | 0,644 | 0,665 |
| CPTAC_alternatif | Favorable | 0,634 | 0,636 | 0,630 |
| CPTAC_alternatif | Intermediate | 0,646 | 0,673 | 0,601 |

## 4. Recalculer le Cox clinique regroupé

Le calcul reprend les patients, transformations et pénalités choisis sur les plis internes archivés de l’étape 12. Un solveur du Cox ridge utilise la vraisemblance partielle de Breslow. Les scores individuels et les probabilités de survie à 12 et 24 mois reproduisent les quatre plis initialement disponibles, à 0,0003 et 0,0001 près respectivement. Le pli 3 peut ainsi être évalué sans consulter ses issues pour choisir un paramètre. Comparaison sur les cinq plis, en C-index Uno à 36 mois.

| cohorte | Clinique | PCA combiné (étape 12) |
|---|---|---|
| Allemagne | 0,668 | 0,660 |
| BeatAML | 0,732 | 0,740 |
| CPTAC | 0,586 | 0,611 |
| Chine | 0,721 | 0,721 |

## 5. Comparer les risques de base

Deux Cox utilisent les mêmes plis externes, coefficients communs aux études, variables et pénalité ridge fixée à 10. La variante stratifiée forme les ensembles à risque au sein de chaque étude et estime quatre risques de base. Les coefficients sont donc aussi réestimés. Les modèles combinés utilisent cinq composantes protéomiques apprises sur l’entraînement. Les probabilités sont évaluées sur des patients des quatre études connues. Les scores et probabilités de la variante à risque de base commun ont été contrôlés avec une seconde implémentation. Le tableau présente le Brier à 24 mois (plus faible est meilleur).

| cible | cohorte | commun | par_etude |
|---|---|---|---|
| alternatif | Allemagne | 0,219 | 0,205 |
| alternatif | BeatAML | 0,181 | 0,174 |
| alternatif | CPTAC | 0,219 | 0,182 |
| alternatif | Chine | 0,190 | 0,190 |
| principal | Allemagne | 0,219 | 0,205 |
| principal | BeatAML | 0,181 | 0,172 |
| principal | CPTAC | 0,229 | 0,192 |
| principal | Chine | 0,189 | 0,190 |

Le changement de définition CPTAC peut aussi modifier les coefficients communs et donc les prédictions dans les autres études. Les risques de base propres à chaque étude requièrent des données de survie dans cette étude pendant l’entraînement. Le transfert vers une cinquième étude demeure une question distincte.

Les fichiers CSV conservent les résultats par pli. Pour reproduire cette étape avec l’environnement Python du projet, exécuter stabilite.py, risque_base.py, diagnostic_ph.py et transfert.py, puis rapport.py.

## 6. Vérifier les risques proportionnels

Diagnostic exploratoire avec un Cox sans pénalité ajusté sur chaque cohorte entière, limité aux patients avec âge, sexe, ELN classé et deux protéines observées. L’âge est exprimé par décennie et les protéines par écart-type de plateforme. Les deux plateformes allemandes ont chacune leur risque de base. Les tests utilisent les résidus de Schoenfeld et le rang du temps. La correction de Benjamini-Hochberg porte sur les 30 tests, y compris la sensibilité CPTAC.

| cohorte | variable | n | deces | p | q_BH |
|---|---|---|---|---|---|
| Chine | ELN_adverse | 374 | 131 | 0,000 | 0,009 |

En Chine, le contraste ELN adverse versus favorable présente un signal de variation dans le temps. Un rapport de risques unique pour ce contraste mérite donc une interprétation prudente. Dans les deux nouvelles cohortes, aucun test ne franchit le seuil ajusté de 0,05. La puissance dépend des effectifs. Les estimations et intervalles du modèle descriptif sont dans diagnostic_PH.csv.

[Méthode des résidus de Schoenfeld, documentation lifelines](https://lifelines.readthedocs.io/en/latest/jupyter_notebooks/Proportional%20hazard%20assumption.html)

### Contraste ELN en Chine avant et après un an

Après observation du signal, deux ajustements descriptifs utilisent les mêmes variables. Le premier censure administrativement à 12 mois. Le second commence à 12 mois chez les patients encore suivis et vivants. Les intervalles de confiance sont ceux de chaque ajustement. Cette exploration ne teste pas directement la différence entre les deux périodes.

| periode | n | deces | HR_adverse_favorable | IC95_bas | IC95_haut |
|---|---|---|---|---|---|
| 0 à 12 mois | 374 | 95 | 2,073 | 1,291 | 3,326 |
| après 12 mois | 257 | 36 | 7,775 | 3,093 | 19,544 |

## 7. Transférer un petit panel vers une quatrième cohorte

Chaque rotation entraîne le Cox ridge stratifié sur trois études. Le panel exploratoire retient les deux gènes ayant les plus grands scores absolus après moyenne des associations avec les résidus cliniques des trois études, pondérées à parts égales. Les protéines de la quatrième étude sont standardisées ensemble sans utiliser ses issues. Cette adaptation transductive suppose que plusieurs protéomes de la plateforme cible sont disponibles. Le test utilise les mêmes 912 patients déjà étudiés au cours du projet et demeure exploratoire.

| etude | BCL2_CD47 | Clinique | Selection |
|---|---|---|---|
| Allemagne | 0,650 | 0,663 | 0,644 |
| BeatAML | 0,739 | 0,733 | 0,680 |
| CPTAC | 0,601 | 0,595 | 0,612 |
| Chine | 0,697 | 0,698 | 0,693 |

Écarts de C-index Harrell contre le modèle clinique. Intervalles conditionnels aux modèles et à la normalisation déjà ajustés, par 1 000 rééchantillonnages appariés des patients de test. Les résultats par sous-groupe et par définition de survie sont archivés.

| etude | modele | delta | IC95_bas | IC95_haut |
|---|---|---|---|---|
| Allemagne | BCL2_CD47 | -0,013 | -0,027 | 0,002 |
| Allemagne | Selection | -0,019 | -0,048 | 0,008 |
| Chine | BCL2_CD47 | -0,002 | -0,007 | 0,004 |
| Chine | Selection | -0,006 | -0,029 | 0,018 |
| BeatAML | BCL2_CD47 | 0,005 | -0,009 | 0,021 |
| BeatAML | Selection | -0,054 | -0,099 | -0,006 |
| CPTAC | BCL2_CD47 | 0,005 | -0,001 | 0,012 |
| CPTAC | Selection | 0,017 | -0,007 | 0,041 |

Le panel appris pour tester CPTAC contient FERMT3 et PYGB. Son score est de 0,612 contre 0,595 pour la clinique seule. Dans BeatAML, le panel appris sur les trois autres cohortes (PYCR1 et RCC1) obtient 0,680 contre 0,733. Les rotations ne dégagent pas de paire universelle.