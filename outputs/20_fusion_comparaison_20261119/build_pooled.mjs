import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const d=JSON.parse(await fs.readFile(new URL('resultats.json',import.meta.url),'utf8'));
const verification=JSON.parse(await fs.readFile(new URL('verification.json',import.meta.url),'utf8'));
const out=new URL('.',import.meta.url).pathname.replace(/^\/([A-Za-z]:)/,'$1');
const wb=Workbook.create(),navy='#243B53';
function sheet(name,widths,n=150){const s=wb.worksheets.add(name);s.showGridLines=false;const a=s.getRangeByIndexes(0,0,n,widths.length);a.format.font={name:'Arial',size:10,color:'#1F2937'};a.format.rowHeight=24;a.format.verticalAlignment='center';widths.forEach((w,i)=>s.getRangeByIndexes(0,i,n,1).format.columnWidth=w);return s;}
function text(s,r,t,title=false){s.getCell(r-1,0).values=[[t]];if(title){s.getCell(r-1,0).format.font={bold:true,size:14,color:navy};s.getCell(r-1,0).format.rowHeight=29;}}
function table(s,r,heads,rows,nums=[],rates=[]){s.getRangeByIndexes(r-1,0,rows.length+1,heads.length).values=[heads,...rows];const h=s.getRangeByIndexes(r-1,0,1,heads.length);h.format.fill=navy;h.format.font={bold:true,color:'#FFFFFF'};h.format.wrapText=true;h.format.rowHeight=40;h.format.horizontalAlignment='center';rows.forEach((_,i)=>{if(i%2===0)s.getRangeByIndexes(r+i,0,1,heads.length).format.fill='#F1F5F9';});for(const c of nums)s.getRangeByIndexes(r,c,rows.length,1).setNumberFormat('0.000');for(const c of rates)s.getRangeByIndexes(r,c,rows.length,1).setNumberFormat('0.0%');return r+rows.length+1;}
function delta(s,start,n,col,up){const r=s.getRangeByIndexes(start-1,col,n,1);r.formulas=Array.from({length:n},(_,i)=>['='+String.fromCharCode(64+col)+(start+i)+'-'+String.fromCharCode(63+col)+(start+i)]);r.setNumberFormat('+0.000;-0.000;0.000');r.conditionalFormats.add('cellIs',{operator:up?'greaterThan':'lessThan',formula:0,format:{fill:'#E6F1E8',font:{color:'#14532D'}}});r.conditionalFormats.add('cellIs',{operator:up?'lessThan':'greaterThan',formula:0,format:{fill:'#FCECED',font:{color:'#991B1B'}}});}
const macro=sheet('Synthèse horizons',[52,15,15,15,15,15,15,17,17],80);macro.tabColor=navy;
text(macro,2,'Données regroupées ou séparées — comparaison appariée',true);
text(macro,3,'912 patients, 3 597 protéines communes, 11 variantes. Moyennes macro : chaque cohorte pèse 25 %.');
text(macro,4,'Δ = regroupé − séparé. Brier : négatif favorable. AUC : positif favorable. Mêmes patients de test et même panel de départ.');
text(macro,5,'CPTAC : durée provisoire. Mito-5 indisponible sur le panel commun. Ordre des modèles fixe, sans classement « Top ».');
let row=7;const report=['# Chantier 4 — regroupement et découpages temporels','','912 patients et 3 597 protéines communes. Comparaison appariée de 11 variantes, 5 plis externes × 3 internes.',''];
for(const horizon of [6,12,18,24]){
 text(macro,row,`Horizon ${horizon} mois`,true);
 const rs=d.models.map(m=>d.comparaison_macro_horizons.find(r=>r.model===m&&r.horizon===horizon));const start=row+1;
 row=table(macro,start,['Modèle','Brier séparé ↓','Brier regroupé ↓','Δ Brier','AUC séparée ↑','AUC regroupée ↑','Δ AUC','Cohortes Brier meilleur /4','Cohortes AUC meilleure /4'],rs.map(r=>[r.label,r.brier_separe,r.brier_regroupe,r.delta_brier,r.auc_separe,r.auc_regroupe,r.delta_auc,r.cohortes_ameliorees_brier,r.cohortes_ameliorees_auc]),[1,2,3,4,5,6]);delta(macro,start+1,rs.length,3,false);delta(macro,start+1,rs.length,6,true);row+=2;
 report.push(`## Horizon ${horizon} mois — moyenne macro`,'','| Modèle | Brier séparé | Brier regroupé | Δ Brier | AUC séparée | AUC regroupée | Δ AUC |','|---|---:|---:|---:|---:|---:|---:|',...rs.map(r=>`| ${r.label} | ${[r.brier_separe,r.brier_regroupe,r.delta_brier,r.auc_separe,r.auc_regroupe,r.delta_auc].map(v=>v==null?'n.e.':v.toFixed(3)).join(' | ')} |`),'');
}
const classes=sheet('Trois et cinq classes',[52,15,15,15,15,15,15,15,15,15,15,15],48);classes.tabColor=navy;
text(classes,2,'Comparer le regroupement pour les deux découpages',true);
text(classes,3,'Scores sur les classes observables seulement ; censure avant 24 mois = indéterminée. Moyennes macro des quatre cohortes.');
text(classes,4,'L’exactitude brute à 3 classes et à 5 classes concerne des tâches différentes. Les gains séparé/regroupé sont calculés au sein de chaque découpage.');
row=6;
for(const cut of ['12/24','6/12/18/24']){
 text(classes,row,cut==='12/24'?'3 classes : ≤12 ; >12–24 ; >24 mois':'5 classes : ≤6 ; >6–12 ; >12–18 ; >18–24 ; >24 mois',true);
 const rs=d.models.map(m=>d.comparaison_macro_classes.find(r=>r.model===m&&r.cut===cut));const start=row+1;
 row=table(classes,start,['Modèle','Exact. séparée','Exact. regroupée','Équilibrée séparée','Équilibrée regroupée','Δ équilibrée','F1 séparé','F1 regroupé','Log-loss séparée ↓','Log-loss regroupée ↓','Δ log-loss','Cohortes améliorées /4'],rs.map(r=>[r.label,r.accuracy_separe,r.accuracy_regroupe,r.balanced_accuracy_separe,r.balanced_accuracy_regroupe,r.delta_balanced_accuracy,r.macro_f1_separe,r.macro_f1_regroupe,r.log_loss_separe,r.log_loss_regroupe,r.delta_log_loss,r.cohortes_ameliorees_balanced_accuracy]),[5,6,7,8,9,10],[1,2,3,4]);delta(classes,start+1,rs.length,5,true);delta(classes,start+1,rs.length,10,false);row+=2;
 report.push(`## Découpage ${cut} — moyenne macro`,'','| Modèle | Équilibrée séparée | Équilibrée regroupée | Écart |','|---|---:|---:|---:|',...rs.map(r=>`| ${r.label} | ${r.balanced_accuracy_separe.toFixed(3)} | ${r.balanced_accuracy_regroupe.toFixed(3)} | ${r.delta_balanced_accuracy.toFixed(3)} |`),'');
}
const hs=sheet('Horizons par cohorte',[17,52,11,10,14,14,14,14,14,14,14,14,14,14,14],185);
text(hs,2,'Résultats appariés par cohorte et horizon',true);text(hs,3,'Brier et AUC IPCW : distribution de censure estimée sur les patients d’entraînement de la même cohorte.');
text(hs,4,'Uno36 est identique sur les quatre lignes horizon d’un modèle ; il est conservé pour le rapprochement avec la sélection interne.');
const hr=d.comparaison_appariee_horizons;
table(hs,6,['Cohorte','Modèle','Mois','N','Brier séparé','Brier regroupé','Δ Brier','AUC séparée','AUC regroupée','Δ AUC','Uno36 séparé','Uno36 regroupé','Δ Uno36','Plis Brier séparé','Plis Brier regroupé'],hr.map(r=>[r.cohort,r.label,r.horizon,r.n,r.brier_separe,r.brier_regroupe,r.delta_brier,r.auc_separe,r.auc_regroupe,r.delta_auc,r.uno36_separe,r.uno36_regroupe,r.delta_uno36,r.brier_folds_separe,r.brier_folds_regroupe]),[4,5,6,7,8,9,10,11,12]);delta(hs,7,hr.length,6,false);delta(hs,7,hr.length,9,true);delta(hs,7,hr.length,12,true);hs.tables.add(`A6:O${6+hr.length}`,true,'HorizonsParCohorte');hs.freezePanes.freezeRows(6);
const cs=sheet('Classes par cohorte',[17,52,18,10,12,12,14,14,14,14,14,14,14,14,14,14,14],97);text(cs,2,'Comparaisons multiclasses par cohorte',true);text(cs,3,'Classes connues uniquement. Équilibrée ajustée = (équilibrée − 1/K)/(1 − 1/K) ; repère descriptif, pas un test de supériorité.');
const cr=d.comparaison_appariee_classes;
table(cs,5,['Cohorte','Modèle','Découpage','N total','Évaluables','Indéterminés','Exact. séparée','Exact. regroupée','Équilibrée séparée','Équilibrée regroupée','Δ équilibrée','F1 séparé','F1 regroupé','Log-loss séparée','Log-loss regroupée','Ajustée séparée','Ajustée regroupée'],cr.map(r=>[r.cohort,r.label,r.cut,r.n,r.evaluables,r.indetermines,r.accuracy_separe,r.accuracy_regroupe,r.balanced_accuracy_separe,r.balanced_accuracy_regroupe,r.delta_balanced_accuracy,r.macro_f1_separe,r.macro_f1_regroupe,r.log_loss_separe,r.log_loss_regroupe,r.balanced_adjusted_separe,r.balanced_adjusted_regroupe]),[10,11,12,13,14,15,16],[6,7,8,9]);delta(cs,6,cr.length,10,true);cs.tables.add(`A5:Q${5+cr.length}`,true,'ClassesParCohorte');cs.freezePanes.freezeRows(5);
const counts=sheet('Effectifs',[20,22,30,14],55);text(counts,2,'Effectifs uniques des classes',true);text(counts,3,'Mêmes patients et mêmes classes observables dans les deux stratégies.');
table(counts,5,['Cohorte','Découpage','Classe observée','Patients'],d.effectifs_classes.map(r=>[r.cohort,r.cut,r.class,r.n]));
const cf=sheet('Confusions',[17,16,52,20,23,23,14],d.matrices_confusion.length+7);text(cf,2,'Matrices de confusion — format filtrable',true);text(cf,3,'Filtrer cohorte, modèle, stratégie et découpage. Ligne observée = colonne prédite : bonne classification.');
table(cf,5,['Stratégie','Cohorte','Modèle','Découpage','Classe observée','Classe prédite','Patients'],d.matrices_confusion.map(r=>[r.strategy,r.cohort,d.labels[r.model],r.cut,r.observed,r.predicted,r.n]));cf.tables.add(`A5:G${5+d.matrices_confusion.length}`,true,'ConfusionsClasses');cf.freezePanes.freezeRows(5);
const notes=[
 ['Population','912 patients, 403 décès, 3 597 protéines initiales communes. Allemagne 252, Chine 374, BeatAML 127, CPTAC 159. Données et partitions sauvegardées dans donnees_fusionnees.joblib.'],
 ['Comparaison appariée','11 variantes réentraînées séparément dans chaque étude et sur l’ensemble fusionné. Chaque patient de test est identique entre les stratégies, avec le même numéro de pli.'],
 ['Classement','Aucun libellé Top : ordre fixe des modèles. Les colonnes Δ indiquent regroupé moins séparé, avec le sens favorable précisé. Une moyenne macro donne le même poids aux quatre cohortes.'],
 ['Protocoles historiques','Nouveau protocole harmonisé sur l’intersection protéique, avec une grille commune. Les résultats des chantiers 1/3 ne constituent pas des comparateurs appariés, car leurs entrées, plis et réglages diffèrent.'],
 ['Mito-5 indisponible','FAM49B/CYRIB manque dans l’intersection. Les modèles Mito-5 linéaire et forêt sont exclus et documentés, sans remplacement par un panel à quatre protéines.'],
 ['Modèles PCA','pca_linear et pca_combined historiques sont regroupés sous clinique + PCA Cox. PCA protéines seules reste une variante distincte.'],
 ['Validation','Une validation imbriquée 5 × 3. Stratification par plateforme et décès dans chaque cohorte. Sélection interne par Uno36, moyenne macro des études pour le regroupé. Pas de sélection après lecture des résultats externes.'],
 ['Prétraitement','Disponibilité ≥80 % et variance non nulle par plateforme, médianes, standardisation et PCA appris seulement sur les entraînements. Les filtres appris peuvent retenir des nombres de protéines différents selon la stratégie.'],
 ['Variables cliniques','Âge, sexe, ELN natifs et indicatrices de données manquantes. Pas d’identifiant de cohorte comme prédicteur. Versions ELN hétérogènes conservées.'],
 ['Grilles','Ridge : alpha 0,1/1/10/100 ; PCA 5/15 composantes et alpha 1/10 ; forêts : 100 arbres, feuilles 5/15, sqrt ; Elastic Net : l1_ratio 0,5, fractions 1/0,5/0,2/0,1.'],
 ['Solveur Cox','Objectif Breslow ridge stable, vérifié contre scikit-survival. Le modèle regroupé partage effets et risque de base. Les candidats internes non convergés sont exclus et consignés.'],
 ['Horizons','Probabilités à 6/12/18/24 mois. Brier IPCW et AUC temporelle : censure apprise sur l’entraînement de la cohorte évaluée. Censure administrative à 48 mois comme dans les analyses sources. Moyenne des cinq plis.'],
 ['Découpage 12/24','Trois classes : décès ≤12 ; décès >12 à ≤24 ; survie au-delà de 24. Probabilités : 1−S12, S12−S24, S24.'],
 ['Découpage 6/12/18/24','Cinq classes : décès ≤6 ; >6 à ≤12 ; >12 à ≤18 ; >18 à ≤24 ; survie au-delà de 24. Différences successives des probabilités de survie.'],
 ['Classes et censure','Classe prédite par argmax. Censure avant 24 = indéterminée. Décès ≤24 ou suivi ≥24 = classe observable. Les scores multiclasses ne corrigent pas le biais de censure.'],
 ['Métriques multiclasses','Prédictions hors entraînement réunies par cohorte, une par patient. Exactitude équilibrée = moyenne des rappels ; F1 macro, log-loss et Brier multiclasse (somme des erreurs carrées, 0 à 2) disponibles en CSV.'],
 ['Trois versus cinq classes','Ce sont des tâches différentes. Une exactitude brute supérieure à trois classes ne prouve pas une amélioration sous-jacente. L’exactitude équilibrée ajustée est seulement un repère commun.'],
 ['Portée des résultats','Gains descriptifs, sans preuve de significativité ni validation externe. Une seule répétition ; les patients de test appartiennent aux études déjà connues dans l’entraînement regroupé. Ce n’est pas un test de transfert vers une nouvelle étude.'],
 ['CPTAC','Origine temporelle et durée de survie principale encore provisoires. Toute conclusion de regroupement incluant CPTAC reste conditionnelle à ce codage.'],
 ['Contrôles',`${verification.n_predictions} prédictions ; ${verification.paired_horizon_rows} comparaisons horizons ; ${verification.paired_class_rows} comparaisons multiclasses. Appariement des patients et plis vérifié. ${verification.outer_errors.length} échec externe, ${verification.metric_errors.length} erreur de métrique.`],
 ['Reproduction','pooled_analysis.py ; summarize_pooled.py ; build_pooled.mjs. Les checkpoints permettent la reprise à code/protocole inchangés. Les incidents, choix et empreintes sont conservés.']
];
const method=sheet('Méthode',[30,135],30);text(method,2,'Protocole et limites',true);table(method,5,['Sujet','Définition'],notes);method.getRange(`B6:B${5+notes.length}`).format.wrapText=true;method.getRange(`A6:B${5+notes.length}`).format.rowHeight=66;
// Summary formulas reference the cohort detail, preserving equal cohort weights.
for(let i=0;i<4;i++)for(let j=0;j<d.models.length;j++){
 const rr=9+i*15+j, detailEnd=6+hr.length;
 for(const [dest,src] of [[1,'E'],[2,'F'],[4,'H'],[5,'I']])macro.getCell(rr-1,dest).formulas=[[`=AVERAGEIFS('Horizons par cohorte'!${src}7:${src}${detailEnd},'Horizons par cohorte'!B7:B${detailEnd},A${rr},'Horizons par cohorte'!C7:C${detailEnd},${[6,12,18,24][i]})`]];
}
for(let i=0;i<2;i++)for(let j=0;j<d.models.length;j++){
 const rr=8+i*15+j, detailEnd=5+cr.length,cut=['12/24','6/12/18/24'][i];
 for(const [dest,src] of [[1,'G'],[2,'H'],[3,'I'],[4,'J'],[6,'L'],[7,'M'],[8,'N'],[9,'O']])classes.getCell(rr-1,dest).formulas=[[`=AVERAGEIFS('Classes par cohorte'!${src}6:${src}${detailEnd},'Classes par cohorte'!B6:B${detailEnd},A${rr},'Classes par cohorte'!C6:C${detailEnd},"${cut}")`]];
}
report.push('## Méthode et limites','',...notes.map(([k,v])=>`- **${k}** : ${v}`));await fs.writeFile(new URL('SYNTHESE_CHANTIER_4.md',import.meta.url),report.join('\n'),'utf8');
wb.recalculate();
const original=hs.getCell(6,4).values[0][0], baseline=macro.getCell(8,1).values[0][0];
hs.getCell(6,4).values=[[original+.1]];wb.recalculate();
if(Math.abs(macro.getCell(8,1).values[0][0]-baseline-.025)>1e-9)throw new Error('Macro recalculation failed');
if(Math.abs(hs.getCell(6,6).values[0][0]-(hs.getCell(6,5).values[0][0]-original-.1))>1e-9)throw new Error('Delta recalculation failed');
hs.getCell(6,4).values=[[original]];wb.recalculate();
await fs.writeFile(`${out}verification_recalcul.json`,JSON.stringify({detail_change:0.1,macro_change:0.025,delta_recalculated:true,input_restored:true},null,2));
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!',options:{useRegex:true,maxResults:20},summary:'Erreurs finales'})).ndjson);
const x=await SpreadsheetFile.exportXlsx(wb);await x.save(`${out}Comparaison_separe_regroupe.xlsx`);
if(!process.argv.includes('--skip-render'))for(const [name,range,file] of [['Synthèse horizons','A1:I22','macro'],['Trois et cinq classes','A1:L22','classes'],['Horizons par cohorte','A1:O15','horizons'],['Classes par cohorte','A1:Q14','cohort_classes'],['Effectifs','A1:D17','effectifs'],['Confusions','A1:G14','confusions'],['Méthode','A1:B12','methode']]){const p=await wb.render({sheetName:name,range,scale:1,format:'png'});await fs.writeFile(`${out}${file}.png`,new Uint8Array(await p.arrayBuffer()));}
console.log('Classeur exporté et sept feuilles rendues.');
