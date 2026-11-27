from pathlib import Path
import nbformat
H=Path(__file__).parent;nb=nbformat.v4.new_notebook();cells=[]
def md(s):cells.append(nbformat.v4.new_markdown_cell(s))
def code(s):cells.append(nbformat.v4.new_code_cell(s))
md('# Panel commun aux quatre ensembles\n\n3 597 gènes, 912 patients, 403 décès. Comparaison de modèles séparés, regroupés et transférés à une quatrième étude. **CPTAC : cible de survie provisoire.** Le transfert comprend une adaptation de la normalisation aux protéomes cibles sans utiliser leurs issues. Ce notebook lit les résultats archivés sans relancer les entraînements.')
code("from pathlib import Path\nimport json\nimport pandas as pd\nfrom IPython.display import display, Image, Markdown\nROOT = Path.cwd()\nRESULTS = ROOT / 'results'\nassert (RESULTS / 'common_prepared.joblib').exists(), 'Ouvrir le notebook depuis son dossier.'\ndef table(name):\n    return pd.read_csv(RESULTS / name, keep_default_na=False, na_values=[''])")
md('## Effectifs et correspondances protéiques\n\nSymboles uniques exacts ; présence exigée aussi dans les deux sous-cohortes allemandes. Les isoformes et peptides mesurés peuvent différer. Aucune sélection sur les issues.')
code("display(table('effectifs_panel_commun.csv'))\ndisplay(table('proteines_communes_correspondances.csv').head(20))")
md('## Modèles séparés, regroupés et transférés\n\nC-index Harrell : moyenne des cinq plis de test de validation croisée pour les modèles séparés/regroupés ; score du jeu cible complet pour le transfert. Les différences sont descriptives ; les partitions séparées et regroupées diffèrent.')
md('Le Cox clinique regroupé a échoué au pli externe 3 par débordement numérique. Ses moyennes et sous-groupes sont exclus ; les cellules correspondantes restent manquantes. Aucun paramètre de remplacement n’a été choisi après les tests.')
code("display(table('comparaison_harrell.csv'))\ndisplay(Image(filename=str(RESULTS / 'figures' / 'comparaison_strategies.png')))\ndisplay(table('comparaison_experiences.csv'))")
md('## Modèle regroupé : ELN, sexe et âge\n\nLe C-index de sous-groupe compare uniquement des patients du même pli. Intervalles conditionnels aux modèles figés. Aucune reclassification ELN commune n’a été inventée.')
code("groups = table('resultats_par_sous_groupe.csv')\nfor cohort in ['Allemagne','Chine','BeatAML','CPTAC']:\n    display(Markdown('### ' + cohort))\n    display(groups[(groups.experience == 'regroupe') & (groups.cohort == cohort) & (groups.model == 'pca_combined')])")
md('## Contrôles de l’évaluation\n\nLes vérifications portent sur les sources, les partitions, la normalisation apprise sur l’entraînement, les adaptations déclarées, les prédictions et la recalculation des métriques.')
code("display(pd.DataFrame(json.loads((RESULTS / 'verification.json').read_text())))")
md('## Limites et protocole\n\nLe regroupement suppose des effets de covariables et un risque de base communs. La cible CPTAC, les versions ELN, les populations et les plateformes sont hétérogènes. L’adaptation transductive n’est pas un déploiement sur un patient isolé. Les deux protéines cibles et la sélection biologique personnelle restent pour la suite.')
code("display(Markdown((ROOT / 'PROTOCOLE_COMMUN.md').read_text(encoding='utf-8')))")
nb.cells=cells;nb.metadata['kernelspec']={'display_name':'Python 3','language':'python','name':'python3'};nbformat.validate(nb);nbformat.write(nb,H/'12_proteines_communes.ipynb')
