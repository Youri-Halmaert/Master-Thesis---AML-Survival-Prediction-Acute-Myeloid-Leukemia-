import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const d=JSON.parse(await fs.readFile(new URL('sous_groupes.json',import.meta.url),'utf8'));
const ageOrder={'<40':0,'40–59':1,'≥60':2,'Manquant':3};
for(const key of ['survival','horizons','remission'])d[key].sort((a,b)=>a.cohorte===b.cohorte&&a.modele===b.modele&&a.variable==='Âge'&&b.variable==='Âge'?(ageOrder[a.groupe]-ageOrder[b.groupe]):0);
const out=new URL('.',import.meta.url).pathname.replace(/^\/([A-Za-z]:)/,'$1');
const wb=Workbook.create(), navy='#243B53';
function sheet(name,widths,rows=160){const s=wb.worksheets.add(name);s.showGridLines=false;const used=s.getRangeByIndexes(0,0,rows,widths.length);used.format.font={name:'Arial',size:10,color:'#1F2937'};used.format.rowHeight=24;used.format.verticalAlignment='center';widths.forEach((w,i)=>s.getRangeByIndexes(0,i,rows,1).format.columnWidth=w);return s;}
function text(s,row,value,title=false){s.getCell(row-1,0).values=[[value]];if(title){s.getCell(row-1,0).format.font={bold:true,size:14,color:navy};s.getCell(row-1,0).format.rowHeight=29;}}
function table(s,row,headers,rows,numberCols=[],percentCols=[]){const full=s.getRangeByIndexes(row-1,0,rows.length+1,headers.length);full.values=[headers,...rows];const h=s.getRangeByIndexes(row-1,0,1,headers.length);h.format.fill=navy;h.format.font={bold:true,color:'#FFFFFF'};h.format.wrapText=true;h.format.rowHeight=38;h.format.horizontalAlignment='center';rows.forEach((r,i)=>{if(i%2===0)s.getRangeByIndexes(row+i,0,1,headers.length).format.fill='#F1F5F9';});for(const col of numberCols)s.getRangeByIndexes(row,col,rows.length,1).setNumberFormat('0.000');for(const col of percentCols)s.getRangeByIndexes(row,col,rows.length,1).setNumberFormat('0.0%');return row+rows.length+1;}
const fmt=v=>v===null?'n.e.':v.toFixed(3);
const report=['# Chantier 5 — performances par sous-groupe','','18 novembre 2026. Prédictions hors entraînement des 28 sélections du chantier 1. Aucun modèle réentraîné.','', '224 lignes de survie, 448 lignes aux horizons 12/24 mois, 60 lignes CR1. Les effectifs sont des patients uniques.',''];
for(const cohort of ['Allemagne','Chine','BeatAML','CPTAC']){
 const s=sheet(cohort,[13,29,10,11,14,14,14,16,16,45]);s.tabColor=navy;
 text(s,2,`${cohort} — survie par ELN, âge et sexe`,true);
 text(s,3,'C-index de Harrell : uniquement les paires du même pli, puis moyenne des répétitions. IC95 % conditionnels, 500 bootstrap patients.');
 text(s,4,'Exactitude 12/24 m : décès prédit si risque ≥ 50 %, parmi les statuts connus. Exclusions et erreurs détaillées dans « Erreurs survie ».');
 text(s,5,'Les petits groupes restent visibles. « n.e. » = non estimable. Âge : <40, 40–59, ≥60 ans. ELN natifs conservés.');
 let row=7;if(cohort==='CPTAC'){text(s,row++,'CPTAC : durée de survie provisoire, définition du point de départ non confirmée.');s.getRange(`A${row-1}:J${row-1}`).format.fill='#FFF2D0';row++;}
 for(const selected of d.selection.filter(r=>r.task==='OS'&&r.cohort===cohort)){
  text(s,row,`${selected.role} — ${selected.label}`,true);
  const rs=d.survival.filter(r=>r.cohorte===cohort&&r.modele===selected.model);
  const values=rs.map(r=>{const h=t=>d.horizons.find(x=>x.cohorte===cohort&&x.modele===r.modele&&x.variable===r.variable&&x.groupe===r.groupe&&x.horizon_mois===t);return [r.variable,r.groupe,r.n,r.deces,r.cindex??'n.e.',r.ic95_bas??'n.e.',r.ic95_haut??'n.e.',h(12).accuracy??'n.e.',h(24).accuracy??'n.e.',r.alerte||''];});
  row=table(s,row+1,['Variable','Groupe','N patients','Décès','C-index ↑','IC95 % bas','IC95 % haut','Exactitude 12 m','Exactitude 24 m','Prudence'],values,[4,5,6],[7,8]);
  s.getRangeByIndexes(row-values.length-1,9,values.length,1).format.wrapText=true;
  for(let i=0;i<values.length;i++)if(String(values[i][9]).length>45)s.getRangeByIndexes(row-values.length-1+i,0,1,10).format.rowHeight=42;
  row+=2;
 }
 report.push(`## ${cohort} — C-index par groupe, modèle Top 1`,'','| Variable | Groupe | N | Décès | C-index | IC95 % conditionnel | Prudence |','|---|---|---:|---:|---:|---|---|');
 const first=d.selection.find(r=>r.cohort===cohort&&r.task==='OS'&&r.role==='Top 1');
 for(const r of d.survival.filter(r=>r.cohorte===cohort&&r.modele===first.model))report.push(`| ${r.variable} | ${r.groupe} | ${r.n} | ${r.deces} | ${fmt(r.cindex)} | ${fmt(r.ic95_bas)} – ${fmt(r.ic95_haut)} | ${r.alerte} |`);
 report.push('');
}
const cr=sheet('Rémission CR1',[13,29,10,10,10,13,13,13,13,14,14,14,14,14,39]);cr.tabColor=navy;
text(cr,2,'Allemagne — rémission CR1 par sous-groupe',true);
text(cr,3,'Six modèles sélectionnés. CR1 oui/non, sans délai. Seuils internes archivés conservés. Effectifs uniques ; confusions moyennes sur 3 répétitions.');
text(cr,4,'VP : CR1 correctement prédite. VN : absence de CR1 correctement prédite. FP : CR1 prédite à tort. FN : CR1 manquée.');
text(cr,5,'Une confusion moyenne peut être fractionnaire. AUC et exactitude équilibrée non estimables si une classe est absente.');
let row=7;
for(const selected of d.selection.filter(r=>r.task==='CR1')){
 text(cr,row,`${selected.role} — ${selected.label}`,true);
 const rs=d.remission.filter(r=>r.modele===selected.model);
 row=table(cr,row+1,['Variable','Groupe','N patients','CR1','Non CR1','VP moyen','VN moyen','FP moyen','FN moyen','Exactitude','Équilibrée','Sensibilité','Spécificité','AUC','Prudence'],rs.map(r=>[r.variable,r.groupe,r.n,r.cr1,r.non_cr1,r.vp,r.vn,r.fp,r.fn,r.accuracy,r.balanced_accuracy??'n.e.',r.sensibilite??'n.e.',r.specificite??'n.e.',r.auc??'n.e.',r.alerte]),[13],[9,10,11,12]);
 cr.getRangeByIndexes(row-rs.length-1,5,rs.length,4).setNumberFormat('0.0');cr.getRangeByIndexes(row-rs.length-1,14,rs.length,1).format.wrapText=true;cr.getRangeByIndexes(row-rs.length-1,0,rs.length,15).format.rowHeight=39;row+=2;
}
text(cr,row+1,'Chine / CPTAC : cible de rémission absente. BeatAML : modèles de rémission non évalués. Aucun résultat artificiel créé.');
const e=sheet('Erreurs survie',[16,46,12,26,11,10,13,13,13,13,13,13,13,13,14,14,14,14,39],455);
text(e,2,'Survie à 12 et 24 mois — erreurs sur les patients évaluables',true);
text(e,3,'Classe positive = décès avant ou à l’horizon. Seuil fixe : probabilité de décès ≥ 0,5. Les censures antérieures sont non évaluables.');
text(e,4,'Moyennes des répétitions, modèles figés. Ces scores sur statuts connus ne corrigent pas le biais de censure et ne sont pas des scores IPCW.');
const rows=d.horizons.map(r=>[r.cohorte,r.libelle,r.variable,r.groupe,r.horizon_mois,r.n,r.n_evaluables,r.n_non_evaluables,r.deces_horizon,r.vivants_horizon,r.vp,r.vn,r.fp,r.fn,r.accuracy,r.balanced_accuracy??'n.e.',r.sensibilite??'n.e.',r.specificite??'n.e.',r.alerte]);
table(e,6,['Cohorte','Modèle','Variable','Groupe','Horizon mois','N total','Évaluables','Non évaluables','Décès horizon','Vivants horizon','VP moyen','VN moyen','FP moyen','FN moyen','Exactitude','Équilibrée','Sensibilité décès','Spécificité survie','Prudence'],rows,[],[14,15,16,17]);
e.getRange('K7:N454').setNumberFormat('0.0');e.getRange('S7:S454').format.wrapText=true;e.getRange('A7:S454').format.rowHeight=40;e.freezePanes.freezeRows(6);
const errorTable=e.tables.add('A6:S454',true,'ErreursSurvie');errorTable.showFilterButton=true;
const methods=[
 ['Sélections','Les 28 lignes du récapitulatif 16 sont conservées : 22 modèles-cohortes de survie et 6 modèles CR1 allemands. Les modèles ne sont pas réentraînés pour les sous-groupes.'],
 ['Cohortes','Allemagne 252, Chine 374, BeatAML 127, CPTAC 159 patients. Trois répétitions pour Allemagne/Chine, une pour BeatAML/CPTAC. Cinq plis externes à chaque répétition.'],
 ['Groupes','ELN natifs sans reclassification ; catégories ambiguës et manquantes conservées. Âge <40, 40–59, ≥60 ans ; âge manquant séparé. Sexe renseigné dans les données. Les trois axes sont analysés séparément, sans intersections ELN × âge × sexe.'],
 ['C-index','Harrell calculé en agrégeant les paires comparables du même pli, puis moyenne des répétitions. Les risques de différents plis ne sont jamais comparés entre eux. Une absence de paire dans une répétition rend la moyenne non estimable.'],
 ['Différence chantier 1','Le chantier 1 rapporte la moyenne des scores par pli, principalement Uno36. Ici, Harrell intra-pli agrège les paires puis moyenne les répétitions ; les scores globaux peuvent donc différer.'],
 ['IC95 %','500 bootstrap de patients au sein de chaque groupe, mêmes poids pour un patient dans toutes les répétitions. Modèles et plis figés, sans réentraînement. Percentiles 2,5/97,5 % si ≥400 tirages estimables. Ces IC sont conditionnels, sans correction des comparaisons multiples.'],
 ['Petits groupes','Signalement n<20 ou moins de 5 événements/positifs ; pour les classifications, aussi moins de 5 négatifs. Ce sont des repères de prudence, pas des seuils de validité statistique.'],
 ['Horizon de survie','Utilisation exclusive des probabilités archivées à 12 et 24 mois. Risque de décès = 1 − survie prédite. Seuil descriptif fixé à 0,5, sans optimisation sur les tests. Les horizons 6/18 mois appartiennent au chantier 3.'],
 ['Censure','Statut connu si décès ≤ horizon ou suivi ≥ horizon. Une censure avant l’horizon est non évaluable, jamais étiquetée survivant. Les non-évaluables sont comptés dans le détail.'],
 ['Biais des scores horizon','Exactitude/sensibilité/spécificité portent seulement sur les statuts connus. Elles ne sont pas corrigées par IPCW et ne mesurent pas la performance dans toute la population. Un taux élevé peut refléter un déséquilibre de classes.'],
 ['Confusions','VP/VN = correctement classés ; FP/FN = erreurs. Pour OS, positif = décès à l’horizon. Pour CR1, positif = rémission. N compte les personnes uniques ; les confusions sont moyennées sur les répétitions et peuvent être fractionnaires.'],
 ['Rémission','CR1 allemande oui/non. Les seuils optimisés dans les plis internes de l’étape 08 sont repris à l’identique. La cible ne mesure pas le délai jusqu’à la rémission.'],
 ['Métriques CR1','Calcul sur les prédictions hors entraînement de chaque répétition, puis moyenne. AUC et exactitude équilibrée restent non estimables si une classe manque. CSV : Brier, IC95 % conditionnel de l’exactitude et scores par répétition également fournis.'],
 ['Indépendance','Les répétitions réutilisent les mêmes patients. Ne pas additionner leurs effectifs, ni interpréter leurs confusions comme de nouveaux patients indépendants. Les sous-groupes ne constituent pas une validation externe.'],
 ['Interprétation','Comparer les résultats avec leurs effectifs et IC. Un C-index différent entre groupes peut refléter une hétérogénéité de risques différente, pas une preuve de discrimination ou de différence intrinsèque de qualité. Aucun test de supériorité de groupe n’est revendiqué.'],
 ['Limites sources','CPTAC : définition de durée provisoire. Allemagne : découverte et ancienne validation regroupées. Chine : prétraitement de lots fourni globalement. ELN de versions différentes entre études.'],
 ['Rémission autres cohortes','Chine et CPTAC : cible de rémission absente des tables analysées. BeatAML : aucun modèle CR1 évalué. Ces catégories ne sont pas remplacées par des scores inventés.'],
 ['Vérifications','Jointures exactes des identifiants, 5 plis par répétition, une prédiction par patient/modèle/répétition, réconciliation des confusions, partitions complètes des groupes. Les C-index BeatAML/CPTAC reproduisent les résultats archivés à 1e-12.'],
 ['Reproduction','analyse_sous_groupes.py [racine_du_projet], puis build_sous_groupes.mjs. CSV complets et scores_par_repetition.csv conservés. verification.json contient les sources et leurs empreintes SHA-256.'],
 ['Sources cliniques','Allemagne : feuille Clinical Characteristics de Data S1 et clinique_validation_evaluation.csv. Chine : blood_bld-2024-027692-mmc2.xlsx. BeatAML/CPTAC : tables cliniques préparées de l’étape 11.'],
 ['Sources prédictions','outputs/08_optimisation/predictions.csv ; outputs/09_chine_modeles/predictions.csv, OS/protocole 08 ; outputs/11_analyse_nouveaux_20261112/results/{BeatAML,CPTAC}/predictions.csv. Sélection : outputs/16_recapitulatif_20261118/recap_data.json.'],
 ['Racine du projet',d.root]
];
const m=sheet('Méthode',[29,135],35);text(m,2,'Méthode et lecture des tableaux',true);table(m,5,['Sujet','Règle appliquée'],methods);m.getRange('B6:B27').format.wrapText=true;m.getRange('A6:B27').format.rowHeight=64;
report.push('## Méthode et limites','',...methods.map(([k,v])=>`- **${k}** : ${v}`));
await fs.writeFile(new URL('SYNTHESE_CHANTIER_5.md',import.meta.url),report.join('\n'),'utf8');
wb.recalculate();console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!',options:{useRegex:true,maxResults:20},summary:'Erreurs finales'})).ndjson);
const xlsx=await SpreadsheetFile.exportXlsx(wb);await xlsx.save(`${out}Performances_par_sous_groupe.xlsx`);
for(const [name,range] of [['Allemagne','A1:J19'],['Chine','A1:J18'],['BeatAML','A1:J20'],['CPTAC','A1:J21'],['Rémission CR1','A1:O18'],['Erreurs survie','A1:S14'],['Méthode','A1:B12']]){const p=await wb.render({sheetName:name,range,scale:1,format:'png'});await fs.writeFile(`${out}${name.replaceAll(' ','_')}.png`,new Uint8Array(await p.arrayBuffer()));}
console.log('Classeur exporté et 7 feuilles rendues.');
