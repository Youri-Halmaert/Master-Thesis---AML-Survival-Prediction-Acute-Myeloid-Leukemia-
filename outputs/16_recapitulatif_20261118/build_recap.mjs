import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const d=JSON.parse(await fs.readFile(new URL('recap_data.json',import.meta.url),'utf8'));
const out=new URL('.',import.meta.url).pathname.replace(/^\/([A-Za-z]:)/,'$1');
const wb=Workbook.create();
const navy='#243B53', blue='#EAF0F6', amber='#FFF2D0';
function sheet(name,widths){
 const s=wb.worksheets.add(name);s.showGridLines=false;
 widths.forEach((v,i)=>s.getRangeByIndexes(0,i,150,1).format.columnWidth=v);
 s.getRangeByIndexes(0,0,150,widths.length).format.font={name:'Arial',size:10,color:'#1F2937'};
 s.getRangeByIndexes(0,0,150,widths.length).format.rowHeight=23;
 s.getRangeByIndexes(0,0,150,widths.length).format.verticalAlignment='center';return s;
}
function text(s,row,value,title=false){s.getCell(row-1,0).values=[[value]];if(title)s.getCell(row-1,0).format.font={bold:true,size:14,color:navy};}
function table(s,row,headers,rows,numCols=[]){
 const range=s.getRangeByIndexes(row-1,0,rows.length+1,headers.length);range.values=[headers,...rows];
 const h=s.getRangeByIndexes(row-1,0,1,headers.length);h.format.fill=navy;h.format.font={bold:true,color:'#FFFFFF'};h.format.wrapText=true;h.format.rowHeight=34;h.format.horizontalAlignment='center';
 rows.forEach((r,i)=>{if(i%2===0)s.getRangeByIndexes(row+i,0,1,headers.length).format.fill='#F3F6F9';});
 for(const c of numCols){const a=s.getRangeByIndexes(row,c,rows.length,1);a.setNumberFormat('0.000');a.format.horizontalAlignment='right';}
 return row+rows.length+1;
}
const os=sheet('Survie',[19,49,13,13,13,13,14,14,14,14]);os.tabColor=navy;
text(os,2,'Survie globale — quatre modèles et références cliniques',true);
text(os,3,'Classement descriptif dans chaque protocole : Uno à 36 mois décroissant. Brier : plus faible = meilleur.');
text(os,4,'Écart-type et étendue : variabilité des répétitions (Allemagne/Chine) ou des plis (BeatAML/CPTAC), pas un IC95 %.');
let row=6;const report=['# Chantier 1 — récapitulatif des modèles','', '18 novembre 2026. Synthèse des résultats enregistrés, sans nouvel entraînement.',''];
for(const c of ['Allemagne','Chine','BeatAML','CPTAC']){
 const rs=d.selected.filter(r=>r.cohort===c&&r.task==='OS'),r0=rs[0];
 const title=`${c} — ${r0.n} patients — protocole ${r0.protocol} — ${r0.reps} × 5 plis externes, 3 plis internes`;
 text(os,row,title,true);os.getRangeByIndexes(row-1,0,1,10).format.rowHeight=29;
 if(c==='CPTAC'){text(os,++row,'Durée OS provisoire : le classement dépend de la définition du suivi.');os.getRangeByIndexes(row-1,0,1,10).format.fill=amber;}
 const start=row+1;
 row=table(os,start,['Sélection','Modèle','Uno 36 m ↑','Harrell ↑','Brier 12 m ↓','Brier 24 m ↓','Écart-type Uno','Min. Uno','Max. Uno','Δ Uno / clinique'],rs.map(r=>[r.role,r.label,...['uno_cindex_36','harrell_cindex','brier_12','brier_24'].map(k=>r.metrics[k]),r.sd,r.minimum,r.maximum,null]),[2,3,4,5,6,7,8,9]);
 rs.forEach((r,i)=>{const ref=rs.findIndex(x=>x.model===(r.model.endsWith('forest')?'clinical_forest':'clinical_linear'));const fallback=rs.findIndex(x=>x.model==='clinical');const base=start+1+(ref>=0?ref:fallback);os.getCell(start+i,9).formulas=[[`=C${start+1+i}-C${base}`]];});
 report.push(`## ${c} — survie`,title,'','| Modèle | Uno 36 m ↑ | Harrell ↑ | Brier 12 m ↓ | Brier 24 m ↓ |','|---|---:|---:|---:|---:|',...rs.map(r=>`| ${r.role} : ${r.label} | ${['uno_cindex_36','harrell_cindex','brier_12','brier_24'].map(k=>r.metrics[k].toFixed(3)).join(' | ')} |`),'');
 row+=2;
}
const cr=sheet('Rémission',[19,49,12,12,12,12,15,14,14,14,14,14]);cr.tabColor=navy;
text(cr,2,'Rémission CR1 — résultats disponibles',true);
text(cr,3,'Allemagne : 252 patients. Protocole 08, validation imbriquée répétée 3 × 5 × 3. Classement par Brier croissant.');
text(cr,4,'CR1 binaire : ces résultats ne prédisent pas le délai jusqu’à la première rémission. Seuils choisis en validation interne.');
const rem=d.selected.filter(r=>r.task==='CR1');
table(cr,6,['Sélection','Modèle','AUC ↑','AP ↑','Brier ↓','Log-loss ↓','Exactitude équilibrée ↑','Sensibilité CR1 ↑','Spécificité ↑','Écart-type Brier','Min. Brier','Max. Brier'],rem.map(r=>[r.role,r.label,...['auc','average_precision','brier','log_loss','balanced_accuracy','sensitivity_CR1','specificity_no_CR1'].map(k=>r.metrics[k]),r.sd,r.minimum,r.maximum]),[2,3,4,5,6,7,8,9,10,11]);
text(cr,15,'Disponibilité dans les quatre cohortes',true);
table(cr,17,['Cohorte','Cible et disponibilité','N patients'],d.availability.map(r=>[r[0],`${r[2]} — ${r[3]}`,r[1]]));
text(cr,23,'Chine : EFS ne remplace pas la rémission. BeatAML : champs de réponse présents, mais aucun modèle évalué.');
text(cr,24,'CPTAC : pas de cible de rémission dans la table clinique inventoriée. Aucune valeur manquante remplacée par zéro.');
text(cr,26,'AP = précision moyenne. Sensibilité : CR1 positive ; spécificité : absence de CR1. Variabilité ≠ intervalle de confiance.');
report.push('## Allemagne — rémission CR1','','| Modèle | AUC ↑ | Brier ↓ | Exactitude équilibrée ↑ | Sensibilité ↑ | Spécificité ↑ |','|---|---:|---:|---:|---:|---:|',...rem.map(r=>`| ${r.role} : ${r.label} | ${['auc','brier','balanced_accuracy','sensitivity_CR1','specificity_no_CR1'].map(k=>r.metrics[k].toFixed(3)).join(' | ')} |`),'','Chine et CPTAC : cible de rémission indisponible dans les tables analysées. BeatAML : modèles de rémission non entraînés. CR1 binaire n’est pas le délai jusqu’à la première rémission.','');
const a=sheet('Résultats sources',[18,12,10,48,12,12,12,...Array(11).fill(13),18,16,16,16,23,85]);
text(a,2,'Résultats archivés — 97 lignes modèle, cible et protocole',true);
text(a,3,'Les protocoles restent séparés. Cellule métrique vide = non applicable à cette cible. Les modèles historiques ne sont pas reclassés avec le protocole 08.');
const metrics=['uno_cindex_36','harrell_cindex','brier_12','brier_24','auc','average_precision','brier','log_loss','balanced_accuracy','sensitivity_CR1','specificity_no_CR1'];
table(a,5,['Cohorte','Protocole','Cible','Modèle','N patients','Répétitions','Plis réalisés',...metrics,'Unité de variation','Écart-type principal','Min. principal','Max. principal','Seuil CR1','Source CSV'],d.all.map(r=>[r.cohort,r.protocol,r.task,r.label,r.n,r.reps,r.folds,...metrics.map(k=>r.metrics[k]??null),r.spread_type,r.sd,r.minimum,r.maximum,r.threshold,`${d.root}/outputs/${r.source}`]),[...Array.from({length:11},(_,i)=>i+7),19,20,21]);
a.getRange('S6:S102').format.wrapText=true;a.getRange('W6:X102').format.wrapText=true;a.getRange('A6:X102').format.rowHeight=49;a.freezePanes.freezeRows(5);
const notes=[
 ['Périmètre','Chantier 1 uniquement : restitution des scores existants, sans réentraînement et sans nouvelle cible temporelle.'],
 ['Sélection principale','Quatre modèles non exclusivement cliniques par cohorte et cible ; clinique linéaire et clinique forêt conservées comme comparateurs lorsqu’elles existent.'],
 ['Sources principales','Allemagne : étape 08 ; Chine : étape 09, protocole 08, OS ; BeatAML/CPTAC : étape 11. Ces ensembles couvrent les comparaisons générales de familles de modèles.'],
 ['Critère de classement','Survie : Uno à 36 mois décroissant. CR1 : Brier croissant, conformément au critère de sélection interne du protocole 08. Égalités numériques : identifiant du modèle.'],
 ['Lecture des écarts','Δ Uno compare chaque modèle à la clinique de même famille (forêt ou linéaire). Les écarts sont descriptifs, sans test de significativité.'],
 ['Interprétation du top','Les quatre modèles peuvent être moins bons que la clinique. La sélection a posteriori des meilleurs scores n’est pas une validation indépendante.'],
 ['Moyennes','Moyenne non pondérée des cinq plis par répétition, puis moyenne des répétitions. Les 97 lignes ont été recalculées depuis les métriques par pli et vérifiées à 1e-10.'],
 ['Variabilité','Trois répétitions : écart-type et min/max des trois moyennes. Une répétition : écart-type et min/max des cinq plis. Ces dispersions ne sont pas des IC95 % et ne sont pas directement comparables entre protocoles.'],
 ['Références historiques','Les protocoles 06/07 et le contrôle previous_clinical sont conservés dans Résultats sources, ainsi que la stratégie inner_selected. Ils ne sont pas fusionnés au classement principal.'],
 ['Étapes 12 à 15','Analyses ciblées du panel commun, de deux protéines, de stabilité ou de calibration : hors classement principal des comparaisons générales. Elles pourront compléter des tableaux dédiés ; aucun classement exhaustif de tous les essais n’est revendiqué.'],
 ['Allemagne','252 patients : découverte et ancienne validation regroupées. Les modèles sont évalués par validation interne ; l’ancienne validation n’est plus un test externe indépendant.'],
 ['Chine','374 patients. OS uniquement pour ce tableau. La correction des lots a été fournie sur toute la cohorte. EFS est un autre critère, exclu ici.'],
 ['BeatAML','127 patients de la population retenue au diagnostic initial. Ne pas confondre avec les 192 protéomes bruts. Rémission non évaluée.'],
 ['CPTAC','159 patients. Durée principale : Days to last contact or death + Status, définition provisoire. La sensibilité avec la durée alternative est conservée séparément dans les sources.'],
 ['Sensibilité CPTAC','Clinique : Uno 0,655 ; PCA combinée : Uno 0,660 avec durée alternative, contre 0,621 et 0,647 avec la durée principale. Les deux modèles seulement ont été réentraînés pour cette sensibilité.'],
 ['Rémission','Les résultats allemands mesurent CR1 oui/non. Aucun résultat temporel ≤12, 12–24 ou >24 mois n’est créé. Les données absentes restent explicitement indisponibles.'],
 ['Modèles','Linéaire en survie : Cox. Linéaire en CR1 : régression logistique. Forêt en survie : forêt de survie ; en CR1 : forêt de classification. PCA : composantes principales.'],
 ['Protéines','Mito-5 et BCL2/CD47 sont ajoutées aux variables cliniques. Les noms originaux des modèles et les scores sources sont conservés dans le script de restitution.'],
 ['Comparaisons','Comparer au sein d’une cohorte et d’un protocole. Cohortes, suivis, plateformes, ELN et protocoles diffèrent ; les scores entre pays ne mesurent pas une supériorité générale.'],
 ['Reproduction','prepare_recap.py [racine_du_projet] lit les CSV sans les modifier et vérifie plis/moyennes. build_recap.mjs génère ce classeur. Sources et SHA-256 dans verification.json.'],
 ['Mise à jour','Ce classeur est un instantané du 18 novembre 2026. Pour mettre à jour les classements, relancer les scripts sur de nouveaux résultats validés.']
];
const m=sheet('Méthode',[29,130]);m.tabColor='#8B95A5';text(m,2,'Méthode, disponibilité et limites',true);
table(m,5,['Sujet','Règle appliquée'],notes);m.getRange(`B6:B${5+notes.length}`).format.wrapText=true;m.getRange(`A6:B${5+notes.length}`).format.rowHeight=61;
report.push('## Méthode et limites','',...notes.map(([k,v])=>`- **${k}** : ${v}`));
await fs.writeFile(new URL('SYNTHESE_CHANTIER_1.md',import.meta.url),report.join('\n'),'utf8');
wb.recalculate();
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!',options:{useRegex:true,maxResults:20},summary:'Erreurs finales'})).ndjson);
console.log((await wb.inspect({kind:'table',range:'Survie!C8:J13',include:'values,formulas',tableMaxRows:6,tableMaxCols:8,maxChars:2500})).ndjson);
const output=await SpreadsheetFile.exportXlsx(wb);await output.save(`${out}Recapitulatif_4_cohortes.xlsx`);
for(const [name,range,file] of [['Survie','A1:J24','survie_1'],['Survie','A25:J46','survie_2'],['Rémission','A1:L26','remission'],['Résultats sources','A1:R11','sources'],['Méthode','A1:B12','methode']]){
 const p=await wb.render({sheetName:name,range,scale:1,format:'png'});await fs.writeFile(`${out}${file}.png`,new Uint8Array(await p.arrayBuffer()));
}
console.log('Export et rendus terminés.');
