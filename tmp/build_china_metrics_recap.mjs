import fs from 'node:fs/promises';
import path from 'node:path';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const root=process.cwd();
const data=JSON.parse(await fs.readFile('tmp/china_metrics_recap.json','utf8'));
const out=path.join(root,'outputs/01a1a7d1-47c8-7160-bff5-03c7060e68fe');
await fs.mkdir(out,{recursive:true});
const wb=Workbook.create();
const common=['Analyse analogue','Modèle','Catégorie','Cohorte','Patients uniques','Répétitions'];
const styles=(s,rows,cols,widths)=>{
 s.showGridLines=false;s.tabColor='#274761';
 s.getRangeByIndexes(0,0,rows,cols).format.font={name:'Arial',size:10,color:'#243746'};
 s.getRangeByIndexes(0,0,rows,cols).format.verticalAlignment='center';
 widths.forEach((w,i)=>s.getRangeByIndexes(0,i,rows,1).format.columnWidth=w);
 s.getRange('A2').format.font={name:'Arial',size:14,bold:true};
};
const table=(s,headers,rows)=>{
 const area=s.getRangeByIndexes(4,0,rows.length+1,headers.length);area.values=[headers,...rows];
 const t=s.tables.add(area,true,`${s.name}Metrics`);t.showFilterButton=true;
 const h=s.getRangeByIndexes(4,0,1,headers.length);
 h.format.fill='#274761';h.format.font={name:'Arial',size:10,bold:true,color:'#FFFFFF'};
 h.format.wrapText=true;h.format.rowHeight=44;h.format.horizontalAlignment='center';
 s.getRangeByIndexes(5,0,rows.length,headers.length).format.rowHeight=23;
 s.getRangeByIndexes(5,4,rows.length,2).setNumberFormat('0');
 s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(2);
 if(JSON.stringify(s.getRangeByIndexes(5,0,rows.length,headers.length).values)!==JSON.stringify(rows)) throw Error(`Cell mismatch ${s.name}`);
};
for(const ep of ['OS','EFS']){
 const s=wb.worksheets.add(ep);const rows=data[ep];
 styles(s,rows.length+5,12,[12,53,25,12,14,12,18,18,18,18,48,35]);
 s.getRange('A2').values=[[ep==='OS'?'Chine · survie globale (OS)':'Chine · survie sans événement (EFS)']];
 s.getRange('A3').values=[['374 patients. Modèles réentraînés en Chine. Validation croisée imbriquée. Protocoles et limites dans Guide.']];
 s.getRange('A3').format.font.italic=true;
 table(s,[...common,'C-index Uno (36 mois)','C-index Harrell','Brier (12 mois)','Brier (24 mois)','Identifiant modèle','Disponibilité'],rows);
 s.getRangeByIndexes(5,6,rows.length,4).setNumberFormat('0.000');
}
const remission=wb.worksheets.add('Remission');
const rr=data.OS.map(r=>[...r.slice(0,5),0,...Array(10).fill('n.a.'),'Non applicable',r[10],'CR1 absente des données']);
styles(remission,rr.length+5,19,[12,53,25,12,14,12,16,16,16,16,18,18,20,20,20,22,24,48,32]);
remission.getRange('A2').values=[['Chine · rémission CR1 non disponible']];
remission.getRange('A3').values=[['Aucune variable CR1 dans le fichier clinique. Aucun modèle de rémission entraîné. EFS ne remplace pas CR1.']];
table(remission,[...common,'AUC ROC','Average precision','Brier CR1','Log-loss','Balanced accuracy','Sensibilité CR1','Spécificité non-CR1','Balanced accuracy (seuil 0,5)','Sensibilité CR1 (seuil 0,5)','Spécificité non-CR1 (seuil 0,5)','Seuil de décision','Identifiant modèle','Disponibilité'],rr);
remission.getRangeByIndexes(5,6,rr.length,10).format.horizontalAlignment='right';
const notes=[
 ['Périmètre','26 variantes analogues aux modèles allemands 06 à 08, évaluées séparément pour OS et EFS. 374 patients chinois.'],
 ['Nature de l’évaluation','Réentraînement et validation croisée internes en Chine. Ce tableau n’évalue pas le transfert de modèles entraînés en Allemagne.'],
 ['Population','Tous les patients fournis, incluant APL, mineurs et différents traitements. Aucune subdivision artificielle exploration/validation.'],
 ['OS et EFS','OS : survie globale, 131 décès. EFS : survie sans événement, 171 événements selon le codage fourni. Critères analysés séparément.'],
 ['CR1','Absente du fichier clinique. Toutes les métriques de rémission sont n.a. Aucun entraînement CR1 ni optimisation de seuil.'],
 ['Effectifs et répétitions CR1','374 patients dans le fichier source, mais aucun statut CR1. Répétitions = 0 : aucun modèle de rémission entraîné. Les variantes sont listées pour repérage.'],
 ['Validation croisée','06/07 : 5 plis externes × 3 internes, une répétition. 08 : trois répétitions. Stratification sur le statut d’événement propre à OS ou EFS.'],
 ['Partitions','Partitions communes à tous les modèles d’un critère. Graines 20261104, 20262104, 20263104. Chaque patient est testé une fois par répétition.'],
 ['Agrégation','Moyenne des cinq plis dans chaque répétition, puis moyenne des répétitions. Aucun intervalle de confiance supposant les plis indépendants.'],
 ['Comparaisons','Comparer les modèles d’une même analyse et d’un même critère. Les populations, technologies et protéomes diffèrent entre Allemagne et Chine.'],
 ['Variables cliniques','Âge, sexe et ELN2017. Quatre covariables codées. Pas d’indicatrice de cohorte.'],
 ['Protéome','10 016 groupes de protéines fournis. Retrait des constantes et standardisation à partir de l’entraînement seulement. Pas de nouveau logarithme.'],
 ['Target proteins · Mito','CYRIB/FAM49B, CSK, NUP88, TPR, MRPL19, appariées par accession UniProt. Cinq marqueurs, pas la signature complète à 31 protéines.'],
 ['Target proteins · thérapeutiques','BCL2 et CD47, appariées par accession UniProt. Toutes les variantes Target proteins incluent les variables cliniques.'],
 ['Voies biologiques','Respiration mitochondriale, apoptose, reformation du pore nucléaire. Un groupe représentatif par gène non ambigu, choisi sans consulter les événements.'],
 ['Modèles linéaires','Cox pénalisés. Elastic-net pour les combinaisons linéaires 06/07, ridge dans 08. Grilles analogues aux analyses allemandes.'],
 ['Budget numérique','Cox elastic-net : 10 000 itérations comme dans Chine 05, contre 200 000 en Allemagne. Les candidats non convergés sont exclus.'],
 ['Forêts de survie','200 arbres pour 06/07. 100 arbres pour 08. Réglages choisis sur Uno à 36 mois dans les plis internes.'],
 ['PCA','06 : 5 ou 15 composantes. 07 : 1/2/3/5 pour Mito, 1/2 pour BCL2/CD47. 08 : 2/5/10/15/25 composantes standardisées sur entraînement.'],
 ['Sélection interne','inner_selected choisit parmi les dix nouveaux modèles de 08 à partir des scores internes seulement. Évaluation sur le test externe du pli.'],
 ['C-index Uno (36 mois)','Concordance avec correction de la censure à 36 mois. Plus élevé = meilleur.'],
 ['C-index Harrell','Concordance en survie. Plus élevé = meilleur.'],
 ['Brier (12 et 24 mois)','Erreur des probabilités de survie avec correction de la censure. Plus faible = meilleur.'],
 ['Temps et censure','Durées en jours converties en mois par division par 30,4375. Censure administrative à 48 mois pour Uno/Brier. IPCW appris sur entraînement.'],
 ['Indisponibilité','n.a. ou cellule vide signifie non calculable, jamais zéro. Un score moyen n’est fourni que si toutes les partitions attendues sont terminées.'],
 ['SHAP','Explications séparées des scores prédictifs. Exactes pour les modèles linéaires 06/07, approximation Monte-Carlo à 32 permutations pour leurs forêts.'],
 ['Prétraitement publié','Les abondances fournies ont déjà été corrigées des effets de lot sur la cohorte entière. Ce prétraitement ne peut pas être réestimé dans chaque pli.'],
 ['Limite de validation','Aucune cohorte externe indépendante. Les comparaisons entre pays restent descriptives. Valeurs sources conservées, affichées à trois décimales.'],
 ['Source des scores','Analyse 09_chine_modeles, comparaison_modeles.csv. Prédictions, partitions, paramètres, échecs et vérifications conservés avec l’analyse.'],
 ['Sources des données','blood_bld-2024-027692-mmc2.xlsx ; Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv.']
];
const g=wb.worksheets.add('Guide');styles(g,notes.length+4,2,[38,115]);g.tabColor='#8798A5';
g.getRange('A2').values=[['Définitions et protocoles chinois']];g.getRange('A4:B4').values=[['Élément','Définition']];
g.getRangeByIndexes(4,0,notes.length,2).values=notes;
g.getRange('A4:B4').format.fill='#274761';g.getRange('A4:B4').format.font.color='#FFFFFF';
g.getRangeByIndexes(4,0,notes.length,2).format.wrapText=true;g.getRangeByIndexes(4,0,notes.length,2).format.rowHeight=42;
g.freezePanes.freezeRows(4);
wb.recalculate();
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:10},maxChars:1000})).ndjson);
for(const [sheetName,range,suffix] of [['OS','A1:L18','OS'],['EFS','A1:L18','EFS'],['Remission','A1:L12','CR1'],['Remission','M5:S12','CR1_status'],['Guide','A1:B18','guide'],['Guide','A19:B34','guide_suite']]){
 const pic=await wb.render({sheetName,range,scale:1.2,format:'png'});
 await fs.writeFile(`tmp/china_recap_${suffix}.png`,new Uint8Array(await pic.arrayBuffer()));
}
await (await SpreadsheetFile.exportXlsx(wb)).save(path.join(out,'Recapitulatif_modeles_Chine.xlsx'));
console.log('Export Chine terminé.');
