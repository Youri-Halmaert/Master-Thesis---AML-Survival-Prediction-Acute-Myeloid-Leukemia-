"""Read-only feasibility audit for time to FIRST remission; does not infer dates."""
from pathlib import Path
from itertools import islice
import json,csv,hashlib,re,sys
import pandas as pd
import openpyxl
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(r'C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche')
OUT=Path(__file__).resolve().parent
sources={};fields=[];sheets=[]
def path(rel):
 p=ROOT/rel;sources[rel]=hashlib.sha256(p.read_bytes()).hexdigest();return p
beat=next((ROOT/'nouvelles données/BeatAML').rglob('PNNL_clinical*.xlsx'))
cptac=next((ROOT/'nouvelles données').rglob('43018*.xlsx'))
specs=[('Allemagne découverte','données allemandes/Data S1 Discovery Cohort.xlsx','Clinical Characteristics',0),('Allemagne validation','données allemandes/Data S3 Validation Cohort.xlsx','Clinical Characteristics',0),('Chine','données chinoises/blood_bld-2024-027692-mmc2.xlsx','Sheet1',1),('BeatAML',str(beat.relative_to(ROOT)),'Summary',0),('CPTAC',str(cptac.relative_to(ROOT)),'Table1',0)]
tables={}
for cohort,rel,sheet,header in specs:
 p=path(rel);df=pd.read_excel(p,sheet_name=sheet,header=header).dropna(axis=1,how='all');df.columns=df.columns.astype(str).str.strip();tables[cohort]=df
 for col in df:
  fields.append({'cohorte':cohort,'fichier':rel,'feuille':sheet,'champ':col,'n_lignes':len(df),'n_renseignes':int(df[col].notna().sum()),'candidat_semantique':bool(re.search(r'remiss|response|CR1|date|duration|RFS|EFS',col,re.I))})
# Inspect all sheet titles and first 12 rows, including supporting participant metadata.
for rel in list(sources)+['données allemandes/Study participants.xlsx']:
 w=openpyxl.load_workbook(path(rel),read_only=True,data_only=True)
 for sh in w:
  first=list(islice(sh.iter_rows(values_only=True),12))
  headers=[[str(v) if v is not None else '' for v in row] for row in first[:2]]
  hits=[{'row':i,'text':str(v)} for i,row in enumerate(first,1) for v in row if isinstance(v,str) and re.search(r'remission|response|CR1',v,re.I)]
  sheets.append({'fichier':rel,'feuille':sh.title,'premieres_lignes':headers,'mentions_reponse':hits})
 w.close()
dictionary=pd.read_excel(path(str(beat.relative_to(ROOT))),sheet_name='DataDictionary',header=None)
dictionary_rows=[]
for field in ['responseToInductionTx','responseDurationToInductionTx','remissionSpecimen','currentTreatmentDuration','overallSurvival']:
 rows=dictionary[dictionary.iloc[:,0].eq(field)]
 assert len(rows)==1,field
 dictionary_rows.append({'champ':field,'definition':str(rows.iloc[0,1]),'notes':str(rows.iloc[0,3])})
duration_definition=next(r['definition'] for r in dictionary_rows if r['champ']=='responseDurationToInductionTx')
assert 'start and end dates' in duration_definition and 'treatment record' in duration_definition
included=pd.read_csv(path('outputs/11_analyse_nouveaux_20261112/results/beataml_clinique_preparee.csv'),index_col='ID')
b=tables['BeatAML'];b=b[b.labId.isin(included.index)].copy();assert len(b)==127
response_counts=b.responseToInductionTx.fillna('Manquant').value_counts().to_dict()
duration=pd.to_numeric(b.responseDurationToInductionTx,errors='coerce')
status=[
 {'cohorte':'Allemagne','n_population':252,'delais_premiere_remission_documentes':0,'champs_disponibles':'CR1 ; RFS [months] ; Relapse Event ; Relapse Date (découverte)','obstacle':'CR1 est binaire ; RFS et rechute ne donnent pas le délai jusqu’à CR1. Date de première rémission absente.'},
 {'cohorte':'Chine','n_population':374,'delais_premiere_remission_documentes':0,'champs_disponibles':'OS ; EFS ; Sample_date','obstacle':'Pas de cible de première rémission ; date de prélèvement et EFS ne remplacent pas la date de CR.'},
 {'cohorte':'BeatAML','n_population':127,'delais_premiere_remission_documentes':0,'champs_disponibles':'responseToInductionTx ; responseDurationToInductionTx ; remissionSpecimen','obstacle':'Le dictionnaire définit la durée comme celle du traitement d’induction, pas comme le délai jusqu’à la réponse.'},
 {'cohorte':'CPTAC','n_population':159,'delais_premiere_remission_documentes':0,'champs_disponibles':'Days to last contact or death ; Death ; Status','obstacle':'Table clinique sans réponse ni date de première rémission.'},
]
for name,rows in [('disponibilite_cible.csv',status),('inventaire_champs.csv',fields),('definitions_beataml.csv',dictionary_rows)]:
 with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
(OUT/'audit_feuilles.json').write_text(json.dumps(sheets,ensure_ascii=False,indent=2),encoding='utf-8')
schema=[
 ('cohorte','Allemagne / Chine / BeatAML / CPTAC','Même nomenclature que les analyses existantes.'),
 ('patient_id','Identifiant de liaison','Identifiant correspondant aux protéomes et tables cliniques.'),
 ('origine_du_delai','Diagnostic ou début de traitement','Définition explicite, cohérente entre patients ; à confirmer avant analyse.'),
 ('date_origine','AAAA-MM-JJ','Peut être remplacée par des délais anonymisés documentés.'),
 ('date_premiere_remission','AAAA-MM-JJ ou vide','Première rémission uniquement, selon une définition CR précisée ; vide n’équivaut pas à absence.'),
 ('delai_premiere_remission_jours','Nombre ou vide','Alternative anonymisée à la date, depuis la même origine ; ne pas utiliser la durée d’induction.'),
 ('critere_remission','CR / CRi / autre définition documentée','Permet de fixer une cible homogène.'),
 ('statut_premiere_remission','observée / non observée / inconnu','Doit décrire le suivi de rémission, pas seulement la survie.'),
 ('dernier_suivi_remission_jours','Nombre','Depuis la même origine ; dernier moment où le statut de rémission a réellement été évalué.'),
 ('deces_jours','Nombre ou vide','Depuis la même origine ; conserver les décès avant rémission comme événements distincts.'),
 ('remission_avant_deces','oui / non confirmé / inconnu / sans objet','Ne pas inférer absence de rémission à partir du seul décès.'),
 ('source_definition','Fichier, feuille et référence du dictionnaire','Traçabilité du délai, de son origine et du statut.')]
with (OUT/'schema_suivi_a_completer.csv').open('w',newline='',encoding='utf-8-sig') as f:
 wr=csv.writer(f);wr.writerow(['champ','format_attendu','explication']);wr.writerows(schema)
with (OUT/'gabarit_suivi_vide.csv').open('w',newline='',encoding='utf-8-sig') as f:csv.writer(f).writerow([x[0] for x in schema])
report=['# Chantier 2 — délai jusqu’à la première rémission','','Audit du 18 novembre 2026. **Entraînement non lancé : la cible temporelle demandée n’est pas documentée dans les fichiers cliniques examinés.** Aucune date, étiquette ou métrique n’a été inventée.','',
 '## Disponibilité dans les populations analysées','','| Cohorte | Patients | Délais de première rémission documentés | Obstacle |','|---|---:|---:|---|']
for r in status:report.append(f"| {r['cohorte']} | {r['n_population']} | 0 | {r['obstacle']} |")
report+=['','Le zéro signifie qu’aucun champ documentant ce délai n’a été trouvé, pas que les patients n’ont pas obtenu de rémission.','',
 '## Vérification décisive dans BeatAML','',
 'Le dictionnaire DataDictionary définit responseDurationToInductionTx comme le nombre de jours entre le début et la fin du premier enregistrement de traitement au stade induction. Une valeur −1 indique une fin non renseignée. Ce n’est donc ni le délai jusqu’à la première rémission, ni une durée de rémission.',
 'responseToInductionTx décrit la réponse associée à ce premier traitement ; remissionSpecimen décrit un prélèvement effectué pendant une rémission, sans en dater le début.','',
 f'Population BeatAML retenue : 127 patients. Réponses enregistrées : {json.dumps(response_counts,ensure_ascii=False)}.',
 f'Durée de traitement : {int(duration.notna().sum())} valeurs numériques renseignées, dont {int(duration.eq(-1).sum())} valeurs −1. Ces valeurs ne seront pas transformées en délais de rémission.','',
 '## Contrôles effectués','',
 'Inventaire des champs des cinq tables cliniques sources (les deux allemandes sont regroupées dans l’analyse), lecture du dictionnaire BeatAML, inspection des titres et des douze premières lignes de toutes les feuilles des six classeurs, dont Study participants. Les feuilles omiques ne sont pas assimilées à des tables longitudinales. Le README CPTAC désigne Table1 comme table clinique ; elle ne contient pas de rémission.',
 'Sources et SHA-256 : verification.json. Détails : inventaire_champs.csv, definitions_beataml.csv et audit_feuilles.json.','',
 '## Définition à conserver pour la suite','',
 '- Classe 1 : première rémission observée à ≤12 mois depuis une origine définie.',
 '- Classe 2 : première rémission observée à >12 et ≤24 mois.',
 '- Classe 3 : première rémission observée à >24 mois.',
 '- « Pas de rémission » nécessite une fenêtre de suivi commune ou une issue terminale clairement documentée. Une absence de rémission au dernier suivi ne démontre pas une absence définitive.',
 '- Un patient censuré avant de pouvoir connaître sa classe reste indéterminé ; il ne devient pas un exemple négatif. Un décès avant rémission reste identifié séparément.',
 '- Les champs CR1, RFS, EFS, OS et durée d’induction ne seront pas substitués au délai de première rémission.','',
 '## Données nécessaires','',
 'Le fichier schema_suivi_a_completer.csv décrit les champs nécessaires. gabarit_suivi_vide.csv contient uniquement leurs en-têtes, sans données synthétiques. Il faut au minimum une définition du point de départ, le délai/date de première rémission, la définition de la rémission et le suivi spécifique de cette issue, avec les décès.',
 'Dès réception de cette table, vérifier les jointures et les effectifs de chaque classe avant de choisir un modèle et son protocole de validation. Aucun tableau de performances temporelles n’est disponible à ce stade.','']
(OUT/'AUDIT_CHANTIER_2.md').write_text('\n'.join(report),encoding='utf-8')
(OUT/'verification.json').write_text(json.dumps({'status':'cible_temporelle_non_documentee','models_trained':0,'metrics_generated':0,'source_sha256':sources,'clinical_fields_inspected':len(fields),'sheets_inspected':len(sheets),'beataml_population':127,'beataml_response_counts':response_counts,'beataml_treatment_duration_present':int(duration.notna().sum()),'beataml_treatment_duration_minus_one':int(duration.eq(-1).sum())},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'cohortes':status,'beataml_reponses':response_counts,'champs':len(fields),'feuilles':len(sheets)},ensure_ascii=False))
