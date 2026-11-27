# Associations pronostiques : première exploration

## Protocole

- 174 patients et 66 décès observés ; exclusions provisoires : F11, F86, F132.
- 5057 groupes testés, sur mesures observées après filtrage de qualité ; pas d'imputation dans l'analyse principale.
- Effectifs par protéine : 140 à 174 patients.
- Cox univarié et Cox ajusté sur âge (par 10 ans) et ELN (référence favorable), non pénalisés.
- HR protéique par écart-type observé ; correction BH séparée sur chaque famille complète.

## Résultats protéiques

- Associations univariées à FDR < 5 % : 3.
- Associations ajustées à FDR < 5 % : 7.
- Ajustements non valides : 0 univariés et 0 ajustés ; messages conservés.
- PTDSS2 [Q9BVG9] : HR = 1.95, IC 95 % = 1.54-2.46, q = 0.000121, n = 152.
- WDR75 [Q8IWA0] : HR = 1.67, IC 95 % = 1.32-2.11, q = 0.0363, n = 174.
- CTSC [P53634] : HR = 1.66, IC 95 % = 1.31-2.11, q = 0.0363, n = 174.
- VAPA [Q9P0L0] : HR = 1.68, IC 95 % = 1.31-2.15, q = 0.0363, n = 174.
- LSS [P48449] : HR = 1.63, IC 95 % = 1.29-2.05, q = 0.0363, n = 166.
- LMF2 [Q9BU23] : HR = 1.67, IC 95 % = 1.31-2.15, q = 0.0417, n = 174.
- TBRG4 [Q969Z0] : HR = 1.66, IC 95 % = 1.29-2.12, q = 0.0458, n = 174.

## Voies biologiques

- Univers d'enrichissement : 4988 gènes représentants non ambigus, choisis sans utiliser la survie.
- 3267 tests Reactome/MitoCarta/MitoPathways ; 0 résultats à q < 0,05 et au moins trois gènes partagés.
- 56 scores mitochondriaux ajustés ; 0 à FDR < 5 %.
- Piste fonctionnelle : LSS, PTDSS2 et VAPA sont annotés au métabolisme des lipides dans Reactome, sans enrichissement significatif après correction.
- TBRG4/FASTKD4 appartient à MitoCarta et intervient dans le métabolisme des ARN mitochondriaux (UniProt Q969Z0). Cela ne démontre pas une voie entière enrichie.
- Score global MitoCarta3 : 652 gènes mesurés, HR = 1.31, q = 0.0895, n = 173.

## Diagnostics et limites

- Risques proportionnels examinés sur 30 candidats ; 0 diagnostics protéiques à q < 0,05.
- Les autres protéines ne sont pas déclarées conformes à l'hypothèse des risques proportionnels.
- Sensibilités ciblées : fichier imputé publié, retour aux 177 patients, stratification par date d'acquisition.
- Les diagnostics après sélection et les sensibilités ne constituent pas une validation indépendante.
- Une association avec un taux instantané de décès plus élevé ou plus faible ne démontre pas une causalité.
- Les voies se recouvrent et les protéines sont corrélées ; enrichissements et scores servent à structurer des hypothèses.
- Les absences MNAR et les différences d'effectif entre protéines peuvent biaiser ou compliquer les associations.
- Le score mitochondrial moyen ne reproduit pas la classification Mito-AML de l'article.

## Prochaine étape

Examiner la stabilité et les diagnostics des candidats, puis comparer des modèles cliniques, protéomiques et combinés dans une validation croisée imbriquée. La liste calculée ici ne sera pas utilisée comme présélection fixe avant cette validation.

## Références

- https://lifelines.readthedocs.io/en/latest/fitters/regression/CoxPHFitter.html
- https://lifelines.readthedocs.io/en/latest/jupyter_notebooks/Proportional%20hazard%20assumption.html
- https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways
- https://reactome.org/download/index.html
- https://www.uniprot.org/uniprotkb/Q969Z0/entry
- Les URL exactes et empreintes des trois références locales figurent dans manifest.json.
