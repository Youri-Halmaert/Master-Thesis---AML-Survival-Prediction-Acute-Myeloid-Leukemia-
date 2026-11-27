"""Create a results notebook; opening/re-running it does not retrain models."""
from pathlib import Path
import json
import nbformat
H=Path(__file__).parent
nb=nbformat.v4.new_notebook()
nb['metadata']['kernelspec']={'display_name':'Python 3','language':'python','name':'python3'}
cells=[]
def md(s):cells.append(nbformat.v4.new_markdown_cell(s))
def code(s):cells.append(nbformat.v4.new_code_cell(s))
md('# BeatAML et CPTAC : analyses de survie\n\nRésultats du 12 novembre 2026. Ce notebook lit les sorties sauvegardées et ne relance pas les entraînements. Voir `PROTOCOLE.md` et `SYNTHESE.md`. **La cible CPTAC reste provisoire** : point de départ non confirmé et deux colonnes de durée discordantes.')
code("from pathlib import Path\nimport pandas as pd\nfrom IPython.display import display, Image, Markdown\nROOT = Path.cwd()\nif not (ROOT / 'results' / 'prepared.joblib').exists():\n    raise RuntimeError('Ouvrir ce notebook depuis le dossier qui contient results/.')\nRESULTS = ROOT / 'results'\ndef table(path):\n    return pd.read_csv(path, keep_default_na=False, na_values=[''])")
md('## Population et choix documentés\n\nBeatAML : 127 patients AML au diagnostic initial, 70 décès ; neuf pertes de suivi censurées selon le dictionnaire. CPTAC : 159 patients, 104 décès ; un prélèvement par cas, doublons et mesures ambiguës écartés. Durée CPTAC principale : Days to last contact or death ; indicateur : Status. Les 58 discordances de durée parmi les décès retenus sont testées dans une sensibilité distincte.')
code("display(table(RESULTS / 'beataml_inclusions.csv').groupby('included').size().rename('effectif'))\ndisplay(table(RESULTS / 'cptac_correspondance_echantillons.csv').groupby(['mapping_unique', 'ms_use', 'selected_specimen']).size().rename('mesures'))")
for name in ['BeatAML','CPTAC']:
 md('## '+name+'\n\nC-index Uno à 36 mois et Brier à 12/24 mois : moyennes sur cinq plis externes. Les cinq plis doivent être estimables pour afficher une métrique globale.')
 code(f"display(table(RESULTS / '{name}' / 'resume_modeles.csv'))\ndisplay(Image(filename=str(RESULTS / 'figures' / '{name}_modeles.png')))\ndisplay(Image(filename=str(RESULTS / 'figures' / '{name}_calibration.png')))")
 md('### Résultats par ELN, sexe et âge\n\nLes comparaisons de risque sont limitées aux paires d’un même pli. IC conditionnels obtenus avec 300 bootstrap, modèles figés. `petit_effectif=True` signale moins de 20 patients ou moins de 5 décès.')
 code(f"groups = table(RESULTS / '{name}' / 'resultats_sous_groupes.csv')\ndisplay(groups[groups['model'].isin(['clinical','pca_combined'])])\ndisplay(Image(filename=str(RESULTS / 'figures' / '{name}_survie.png')))\ndisplay(Image(filename=str(RESULTS / 'figures' / '{name}_qualite_pca.png')))")
md('## Sensibilité CPTAC\n\nMême population et mêmes plis. Réentraînement de Cox clinique et PCA + Cox combiné en utilisant Death pour les décédés. Ce scénario ne valide pas la définition des temps et ne doit pas être choisi parce que son score serait meilleur.')
code("display(table(RESULTS / 'sensibilite_codage_cptac.csv'))")
md('## Contrôles\n\nImputation, filtre de disponibilité, standardisation et PCA appris dans chaque entraînement. Aucun score d’entraînement n’est présenté comme une performance prédictive. Vérifications des sources, des partitions disjointes, des probabilités et des métriques recalculées :')
code("import json\ndisplay(pd.DataFrame(json.loads((RESULTS / 'verification.json').read_text())))")
md('## Comprendre Cox\n\nLa vraisemblance partielle est le critère utilisé pour apprendre un score de risque ; elle n’est pas la valeur clinique prédite. La fiche ci-dessous détaille cette distinction avec trois patients.')
code("display(Markdown((ROOT / 'EXPLIQUER_COX.md').read_text(encoding='utf-8')))")
nb.cells=cells;nbformat.validate(nb)
nbformat.write(nb,H/'11_analyse_nouveaux_datasets.ipynb')
print('Notebook créé et structure validée.')
