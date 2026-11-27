import fs from 'node:fs/promises';
import path from 'node:path';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';

const root = process.cwd();
const data = JSON.parse(await fs.readFile(path.join(root,'tmp/metrics_recap.json'),'utf8'));
const outputDir = path.join(root,'outputs/01a1a7d1-47c8-7160-bff5-03c7060e68fe');
await fs.mkdir(outputDir,{recursive:true});
const wb = Workbook.create();
const common = ['Analyse','Modèle','Catégorie','Cohorte','Patients uniques','Répétitions'];
const specs = [
 ['Survie',[...common,'C-index Uno (36 mois)','C-index Harrell','Brier (12 mois)','Brier (24 mois)','Identifiant modèle'],[10,53,25,26,13,12,17,17,17,17,48]],
 ['Remission',[...common,'AUC ROC','Average precision','Brier CR1','Log-loss','Balanced accuracy','Sensibilité CR1','Spécificité non-CR1','Balanced accuracy (seuil 0,5)','Sensibilité CR1 (seuil 0,5)','Spécificité non-CR1 (seuil 0,5)','Seuil de décision','Identifiant modèle'],[10,53,25,26,13,12,16,16,16,16,18,18,19,20,20,22,24,48]]
];
for(const [name,headers,widths] of specs){
 const s=wb.worksheets.add(name); s.showGridLines=false; s.tabColor='#274761';
 const rows=data[name]; const n=rows.length+5; const width=headers.length;
 s.getRangeByIndexes(0,0,n,width).format.font={name:'Arial',size:10,color:'#243746'};
 s.getRange('A2').values=[[name==='Survie'?'Survie · comparaison de tous les modèles':'Rémission CR1 · comparaison de tous les modèles']];
 s.getRange('A2').format.font={name:'Arial',size:14,bold:true};
 s.getRange('A3').values=[['Analyses 06 à 08. Moyennes de validation croisée. Définitions et protocoles dans Guide.']];
 s.getRange('A3').format.font.italic=true;
 s.getRangeByIndexes(4,0,rows.length+1,width).values=[headers,...rows];
 const t=s.tables.add(s.getRangeByIndexes(4,0,rows.length+1,width),true,`${name}Metrics`);
 t.showFilterButton=true;
 const header=s.getRangeByIndexes(4,0,1,width);
 header.format.fill='#274761'; header.format.font={name:'Arial',size:10,bold:true,color:'#FFFFFF'};
 header.format.wrapText=true; header.format.rowHeight=42; header.format.horizontalAlignment='center';
 header.format.verticalAlignment='center';
 s.getRangeByIndexes(5,0,rows.length,width).format.rowHeight=22;
 s.getRangeByIndexes(5,0,rows.length,width).format.verticalAlignment='center';
 s.getRangeByIndexes(5,6,rows.length,name==='Survie'?4:10).setNumberFormat('0.000');
 s.getRangeByIndexes(5,4,rows.length,2).setNumberFormat('0');
 widths.forEach((w,i)=>s.getRangeByIndexes(0,i,n,1).format.columnWidth=w);
 for(let r=0;r<rows.length;r++) if(r===0 || rows[r][0]!==rows[r-1][0] || rows[r][3]!==rows[r-1][3]){
   s.getRangeByIndexes(r+5,0,1,width).format.borders={top:{style:'thin',color:'#91A8BB'}};
 }
 s.freezePanes.freezeRows(5); s.freezePanes.freezeColumns(2);
 // Validate every displayed cell against the extracted source data before export.
 if(JSON.stringify(s.getRangeByIndexes(5,0,rows.length,width).values)!==JSON.stringify(rows)) throw new Error(`Value mismatch ${name}`);
}
const g=wb.worksheets.add('Guide'); g.showGridLines=false; g.tabColor='#8798A5';
const notes=[
 ['Périmètre','26 variantes issues des analyses 06 à 08. Chaque variante est évaluée pour la survie et la rémission, sur trois populations.'],
 ['Populations','Toutes : 252 patients. Exploration : 177. Validation (intégrée) : 75. Les deux cohortes sont mélangées pour l’entraînement.'],
 ['Interprétation','La cohorte « Validation (intégrée) » est un sous-groupe de validation croisée. Ce n’est plus une validation externe indépendante.'],
 ['Agrégation','06 et 07 : moyenne de 5 plis externes. 08 : moyenne des 5 plis dans chaque répétition, puis moyenne de 3 répétitions.'],
 ['Comparaisons','Comparer en priorité les modèles au sein d’une même analyse. Les protocoles 06/07 et 08 diffèrent. Aucun intervalle de confiance n’est ajouté.'],
 ['Analyse 06','Protéome complet, clinique, PCA et random forest. Validation croisée imbriquée : 5 plis externes et 3 internes, une répétition.'],
 ['Analyse 07','Clinique + Target proteins. Mêmes partitions que 06. Les comparateurs déjà présents dans 06 ne sont pas dupliqués.'],
 ['Analyse 08','Optimisation et sélection internes, 3 répétitions de 5 × 3 plis. Composantes PCA standardisées. Les hyperparamètres diffèrent de 06/07.'],
 ['Modèles linéaires','Survie : modèles de Cox pénalisés. Rémission : régression logistique pénalisée. Les pénalisations dépendent de l’analyse.'],
 ['Random forest','Forêt de survie pour la survie, forêt de classification pour CR1. 200 arbres dans 06/07, 100 arbres dans 08.'],
 ['PCA','Réduction de dimension avant le modèle prédictif. PCA n’est pas, à elle seule, un algorithme de prédiction.'],
 ['SHAP','Méthode d’explication des prédictions. Ce n’est ni un modèle supplémentaire ni une métrique de performance.'],
 ['Target proteins · Mito','FAM49B (CYRIB), CSK, NUP88, TPR, MRPL19 : cinq marqueurs cités dans l’article, pas l’intégralité de la signature à 31 protéines.'],
 ['Target proteins · thérapeutiques','BCL2 et CD47. Les variantes Target proteins incluent aussi les variables cliniques.'],
 ['Voies biologiques','Trois scores d’abondance : respiration mitochondriale, apoptose et reformation du pore nucléaire. Ces scores ne mesurent pas directement l’activité.'],
 ['Sélection interne','inner_selected choisit parmi les dix nouveaux modèles de 08 dans les plis internes, puis est évalué sur les plis externes.'],
 ['C-index Uno (36 mois)','Discrimination en survie avec correction de la censure, horizon 36 mois. Plus élevé = meilleur.'],
 ['C-index Harrell','Concordance en survie. Plus élevé = meilleur.'],
 ['Brier (12 et 24 mois)','Erreur des probabilités de survie, avec prise en compte de la censure. Plus faible = meilleur.'],
 ['AUC ROC','Discrimination de CR1. Plus élevée = meilleure.'],
 ['Average precision','Résumé de la courbe précision-rappel pour CR1. Plus élevée = meilleure. Dépend aussi de la prévalence de CR1.'],
 ['Brier CR1 et log-loss','Erreurs des probabilités de rémission. Plus faibles = meilleures.'],
 ['Balanced accuracy','Moyenne de la sensibilité CR1 et de la spécificité non-CR1. Plus élevée = meilleure.'],
 ['Sensibilité CR1','Proportion de patients en rémission correctement classés comme CR1. Plus élevée = meilleure.'],
 ['Spécificité non-CR1','Proportion de patients sans rémission correctement classés comme non-CR1. Plus élevée = meilleure.'],
 ['Seuil de décision','06/07 et previous_clinical : 0,5. Autres modèles de 08 : seuil choisi dans les plis internes, séparément pour chaque pli externe.'],
 ['Colonnes au seuil 0,5','Contrepartie à seuil fixe pour les modèles de 08. Pour 06/07, elles recopient les métriques principales, déjà calculées au seuil 0,5.'],
 ['Précision numérique','Valeurs sources conservées, affichées à trois décimales. Toutes les métriques sont sans unité. Aucun réentraînement pour ce tableau.'],
 ['Limites communes','Pas de nouvelle validation externe. Les protéines choisies dans l’article et les données pré-imputées imposent les limites déjà documentées dans les analyses.'],
 ...data.sources.map(([id,src])=>[`Source analyse ${id}`,src])
];
g.getRange('A2').values=[['Définitions et protocoles']];
g.getRange('A4:B4').values=[['Élément','Définition']];
g.getRangeByIndexes(4,0,notes.length,2).values=notes;
g.getRangeByIndexes(0,0,notes.length+4,2).format.font={name:'Arial',size:10,color:'#243746'};
g.getRange('A2').format.font={name:'Arial',size:14,bold:true};
g.getRange('A4:B4').format.fill='#274761'; g.getRange('A4:B4').format.font.color='#FFFFFF';
g.getRange('A4:B4').format.font.bold=true;
g.getRange(`A5:B${notes.length+4}`).format.wrapText=true;
g.getRange(`A5:B${notes.length+4}`).format.rowHeight=40;
g.getRange(`A4:B${notes.length+4}`).format.verticalAlignment='center';
g.getRange(`A1:A${notes.length+4}`).format.columnWidth=36;
g.getRange(`B1:B${notes.length+4}`).format.columnWidth=115;
g.freezePanes.freezeRows(4);
wb.recalculate();
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:10},maxChars:1000})).ndjson);
for(const [sheetName,range,suffix] of [['Survie','A1:K18','survie'],['Remission','A1:L18','remission'],['Remission','M5:R18','remission_seuils'],['Guide','A1:B18','guide'],['Guide','A19:B36','guide_suite']]){
 const p=await wb.render({sheetName,range,scale:1.3,format:'png'});
 await fs.writeFile(path.join(root,`tmp/recap_${suffix}.png`),new Uint8Array(await p.arrayBuffer()));
}
const out=await SpreadsheetFile.exportXlsx(wb);
await out.save(path.join(outputDir,'Recapitulatif_modeles_Allemagne.xlsx'));
console.log('Export terminé. 156 lignes de résultats vérifiées.');
