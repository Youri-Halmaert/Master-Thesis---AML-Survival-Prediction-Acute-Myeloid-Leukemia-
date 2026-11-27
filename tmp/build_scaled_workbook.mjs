import fs from 'node:fs/promises';
import path from 'node:path';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';
const root=process.cwd();
const d=JSON.parse(await fs.readFile(path.join(root,'tmp/scaled_payload.json'),'utf8'));
const wb=Workbook.create();
function add(name, values, numericStart=null) {
 const s=wb.worksheets.add(name); s.showGridLines=false;
 for(let i=0;i<values.length;i+=250) s.getRangeByIndexes(i,0,Math.min(250,values.length-i),values[0].length).values=values.slice(i,i+250);
 s.getRangeByIndexes(0,0,1,values[0].length).format={fill:'#233B5D',font:{name:'Arial',bold:true,color:'#FFFFFF',size:10},wrapText:true,rowHeight:44,columnWidth:15};
 s.getRangeByIndexes(1,0,values.length-1,Math.min(4,values[0].length)).format.wrapText=true;
 s.getRangeByIndexes(0,0,values.length,Math.min(4,values[0].length)).format.columnWidth=25;
 if(numericStart!==null)s.getRangeByIndexes(1,numericStart,values.length-1,values[0].length-numericStart).setNumberFormat('0.0000');
 s.freezePanes.freezeRows(1); s.freezePanes.freezeColumns(name==='Clinique'?1:2);
 console.log('Prepared',name,values.length,values[0].length);return s;
}
const scaled=add('Proteome standardise',d.scaled,4);
scaled.getRangeByIndexes(1,6,d.n_proteins,1).setNumberFormat('0');
scaled.getRange('E1:G1').format.columnWidth=20;
add('Proteome impute log2',d.raw,4);
const cv=d.clinical.map(row=>row.map(v=>v && typeof v==='object' && v.date ? new Date(v.date) : v));
const cl=add('Clinique',cv);
cl.getRange('C2:E178').setNumberFormat('0.00');
cl.getRange('R2:R178').setNumberFormat('0.00');
cl.getRange('T2:T178').setNumberFormat('yyyy-mm-dd');
cl.getRange('U2:U178').setNumberFormat('0.00');
cl.getRange('G1:G178').format.columnWidth=48;
const notes=[['Champ','Description'],
 ['Objet','Cohorte allemande de découverte. Données de travail issues du protéome imputé publié.'],
 ['Effectifs',`${d.patients.length} patients ; ${d.n_proteins} groupes protéiques. Aucun patient exclu de cet export.`],
 ['Source','Data S1 Discovery Cohort.xlsx ; feuilles Imputed Proteome et Clinical Characteristics.'],
 ['Échelle source','Valeurs déjà en log2. Aucun nouveau logarithme ni retour aux intensités.'],
 ['Transformation','z = (x - moyenne de la protéine) / écart-type de la protéine.'],
 ['Écart-type','Population : division de la variance par n (ddof=0), comme StandardScaler.'],
 ['Population de centrage','Les 177 patients de découverte, indépendamment de leur survie ou rémission.'],
 ['Lecture','0 = moyenne de la cohorte ; +1 = un écart-type au-dessus. Valeurs non bornées à [0,1] ou [-1,1].'],
 ['Paramètres','Colonnes E à G de Proteome standardise : moyenne log2, écart-type log2 et indicateur de protéine constante.'],
 ['Constantes',`${d.n_constants} protéines constantes. Convention : z=0 et indicateur=1 si écart-type nul.`],
 ['Organisation','Une ligne par groupe protéique ; colonnes patients reliées à Clinique par ID. Annotations conservées sans fusion.'],
 ['Export','Valeurs numériques calculées, non arrondies en mémoire ; affichage à quatre décimales. Export statique, sans recalcul automatique.'],
 ['Évaluation prédictive','Utiliser Proteome impute log2 et recalculer le scaling dans chaque apprentissage. Ne pas évaluer un modèle à partir du scaling global.'],
 ['Validation allemande','Les 75 patients de validation ne sont pas inclus. Leur harmonisation SILAC reste à définir avant application du modèle.'],
 ['Clinique','Sexe, âge, ELN, survie et CR1 conservés. Aucune nouvelle cible binaire ni recodification clinique dans cet export.'],
 ['Qualité','F11, F86 et F132 sont conservés ; exclusions provisoires des analyses précédentes à réexaminer.'],
 ['Reproductibilité',`Empreinte SHA-256 de la source : ${d.source_sha256}`],
 ['Date','2026-10-31']];
const method=add('Methode',notes);
method.freezePanes.unfreeze();method.getRange('A1:A19').format.columnWidth=28;method.getRange('B1:B19').format.columnWidth=105;
method.getRange('A2:B19').format.rowHeight=44;method.getRange('A2:B19').format.wrapText=true;
wb.recalculate();
console.log((await wb.inspect({kind:'region',sheetId:scaled.id??'Proteome standardise',range:'E1:J4',maxChars:1500,tableMaxRows:4,tableMaxCols:6})).ndjson);
for(const [name,range,filename] of [['Proteome standardise','E1:L8','scaled'],['Proteome impute log2','A1:H8','raw'],['Clinique','A1:F8','clinical'],['Methode','A1:B19','method']]){
 const img=await wb.render({sheetName:name,range,scale:1,format:'png'});
 await fs.writeFile(path.join(root,`tmp/scaled_${filename}.png`),new Uint8Array(await img.arrayBuffer()));
}
console.log('Exporting workbook');
const dir=path.join(root,'données allemandes','données scalées');await fs.mkdir(dir,{recursive:true});
const dest=path.join(dir,'Allemagne_decouverte_proteome_standardise.xlsx');
await (await SpreadsheetFile.exportXlsx(wb)).save(dest);
console.log(dest);
