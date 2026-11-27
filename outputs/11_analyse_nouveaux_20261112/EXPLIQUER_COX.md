# Expliquer Cox au tuteur

## Le message à retenir

« Le modèle apprend un score de risque à partir de l’âge, du sexe, de l’ELN et/ou des protéines. La vraisemblance partielle sert à ajuster ce score en comparant, à chaque décès, le patient décédé aux patients encore suivis et à risque. Le modèle ne prédit donc pas la vraisemblance partielle comme une valeur clinique individuelle. »

## Données observées, sortie du modèle et apprentissage

Pour chaque patient, les entrées sont les covariables disponibles au moment de la prédiction. La cible contient deux valeurs : durée observée et indicateur décès/censure. Une censure signifie que le décès n’est pas observé avant la fin du suivi ; elle ne signifie pas que le patient ne mourra jamais.

Dans un Cox linéaire, le score est η = xᵀβ. Le modèle suppose h(t|x) = h₀(t) exp(η). À covariables fixes, le rapport de risques instantanés entre deux patients est exp(η₁−η₂), constant dans le temps sous l’hypothèse de risques proportionnels. Un score élevé indique un risque instantané plus élevé. Ce n’est pas une durée de vie, une probabilité de décès ni un nombre de mois restants.

Sans événements ex æquo, la vraisemblance partielle est le produit, sur les décès observés, de :

    exp(score du patient décédé) / somme exp(scores des patients encore à risque)

Les patients censurés participent aux ensembles à risque jusqu’à leur censure. Ils ne produisent pas de terme de décès à cette date. Les décès ex æquo nécessitent une convention de calcul ; elle est gérée par l’implémentation et doit être conservée lors des comparaisons.

## Exemple à trois patients

| Patient | Observation | exp(score) |
|---|---|---:|
| A | décès au mois 3 | 1 |
| B | décès au mois 1 | 2 |
| C | censuré au mois 2 | 3 |

Au mois 1, A, B et C sont encore à risque. La contribution du décès de B est 2/(1+2+3) = 1/3. Au mois 2, C est censuré et quitte l’ensemble à risque. Au mois 3, seul A reste ; sa contribution vaut 1. La vraisemblance partielle est donc 1/3. Si le modèle attribue à B un poids de risque de 4, en gardant les autres poids identiques, le premier terme devient 4/(1+4+3) = 1/2. Cette observation est alors mieux expliquée.

Cet exemple n’affirme pas que C aurait vécu plus longtemps que A : on ne connaît pas son devenir après le mois 2.

## Pourquoi « partielle » ?

Dans la comparaison conditionnelle à chaque décès, le risque de base h₀(t) s’annule. On peut donc estimer les coefficients sans spécifier sa forme pendant cette étape. Pour prédire une probabilité de survie à 12 ou 24 mois, il faut ensuite estimer le risque de base cumulé H₀(t) sur l’entraînement :

    S(t|x) = exp[−H₀(t) exp(η)]

La calibration des probabilités est une question différente du classement des risques. Deux modèles peuvent classer les patients de façon similaire et produire des probabilités très différentes.

## Ce que font nos modèles

- Cox clinique : coefficients de l’âge, du sexe et de l’ELN, avec régularisation ridge.
- Cox elastic net : le critère d’apprentissage combine vraisemblance partielle et pénalité. La pénalité est indispensable lorsque les milliers de protéines dépassent largement le nombre de patients ; elle peut ramener des coefficients à zéro. La sélection produite ici appartient au modèle, elle ne constitue pas encore notre sélection biologique personnelle.
- PCA + Cox : le modèle utilise des composantes du protéome apprises sans les issues, puis estime le risque par Cox.
- Forêt de survie : modèle différent, qui n’est pas ajusté par la même vraisemblance partielle de Cox. Ne pas présenter toutes les familles comme des régressions de Cox.

Les hyperparamètres sont choisis sur les plis internes. Les scores annoncés sont calculés sur les patients des plis externes qui n’ont pas servi à ajuster le modèle correspondant.

## Comment lire nos résultats

Le C-index évalue le classement des risques parmi les paires comparables ; il ne s’agit pas d’un pourcentage de patients dont la date de décès est correctement prédite. Le Brier à 12 ou 24 mois évalue l’erreur des probabilités en tenant compte de la censure. La vraisemblance partielle, le C-index et le Brier sont donc trois objets différents.

Un bon résultat global ne garantit pas un bon classement à l’intérieur de chaque groupe ELN. Une partie du classement global peut simplement venir des différences entre groupes. C’est précisément pourquoi le tuteur demande des résultats séparés.

Dans CPTAC, cette explication suppose en plus une durée de suivi correctement définie. Le choix provisoire de la colonne ne résout pas cette incertitude, même si le modèle obtient un C-index élevé.

## Références

- [Documentation du modèle Cox, scikit-survival](https://scikit-survival.readthedocs.io/en/stable/api/generated/sksurv.linear_model.CoxPHSurvivalAnalysis.html).
- [Formulation de la vraisemblance partielle, notes EPFL](https://www.epfl.ch/labs/stat/wp-content/uploads/2018/06/notes7.pdf).
- [Évaluation des modèles de survie, scikit-survival](https://scikit-survival.readthedocs.io/en/v0.23.1/user_guide/evaluating-survival-models.html).
