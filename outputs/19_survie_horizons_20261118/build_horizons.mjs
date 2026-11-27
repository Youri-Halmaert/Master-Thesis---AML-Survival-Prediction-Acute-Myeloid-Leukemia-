import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const d=JSON.parse(await fs.readFile(new URL('resultats.json',import.meta.url),'utf8'));
const conf=JSON.parse(await fs.readFile(new URL('confusions.json',import.meta.url),'utf8'));
const out=new URL('.',import.meta.url).pathname.replace(/^\/([A-Za-z]:)/,'$1');
const wb=Workbook.create(),navy='#243B53',names=['Allemagne','Chine','BeatAML','CPTAC'],H=[6,12,18,24],classes=['≤6 mois','>6–12 mois','>12–18 mois','>18–24 mois','>24 mois'];
function sheet(name,widths,n=150){const s=wb.worksheets.add(name);s.showGridLines=false;const a=s.getRangeByIndexes(0,0,n,widths.length);a.format.font={name:'Arial',size:10,color:'#1F2937'};a.format.rowHeight=24;a.format.verticalAlignment='center';widths.forEach((w,i)=>s.getRangeByIndexes(0,i,n,1).format.columnWidth=w);return s;}
function text(s,r,t,title=false){s.getCell(r-1,0).values=[[t]];if(title){s.getCell(r-1,0).format.font={bold:true,size:14,color:navy};s.getCell(r-1,0).format.rowHeight=29;}}
function table(s,r,headers,rows,nums=[],rates=[]){s.getRangeByIndexes(r-1,0,rows.length+1,headers.length).values=[headers,...rows];const h=s.getRangeByIndexes(r-1,0,1,headers.length);h.format.fill=navy;h.format.font={bold:true,color:'#FFFFFF'};h.format.wrapText=true;h.format.rowHeight=38;h.format.horizontalAlignment='center';rows.forEach((_,i)=>{if(i%2===0)s.getRangeByIndexes(r+i,0,1,headers.length).format.fill='#F1F5F9';});for(const c of nums)s.getRangeByIndexes(r,c,rows.length,1).setNumberFormat('0.000');for(const c of rates)s.getRangeByIndexes(r,c,rows.length,1).setNumberFormat('0.0%');return r+rows.length+1;}
const s=sheet('Comparaison horizons',[19,49,13,13,13,13,13,13,13,13]);s.tabColor=navy;
text(s,2,'Survie à 6, 12, 18 et 24 mois',true);
text(s,3,'Mêmes modèles et partitions que le chantier 1. Brier et AUC temporelle corrigés de la censure (IPCW).');
text(s,4,'Comparer les modèles au même horizon et dans la même cohorte. Les scores à 12/24 mois reproduisent les résultats archivés.');
let row=6;const report=['# Chantier 3 — catégories et horizons de survie','','18 novembre 2026. 22 sélections du chantier 1, quatre cohortes, 12 698 prédictions hors entraînement (répétitions incluses).',''];
for(const name of names){
 const selected=d.selection.filter(x=>x.cohort===name);text(s,row,`${name} — ${selected[0].n} patients — ${selected[0].reps} répétition(s) × 5 plis`,true);
 if(name==='CPTAC'){text(s,++row,'Durée de survie provisoire : résultats conditionnels au codage historique CPTAC.');s.getRange(`A${row}:J${row}`).format.fill='#FFF2D0';}
 const values=selected.map(sel=>{const rs=H.map(t=>d.horizons.find(r=>r.cohorte===name&&r.modele===sel.model&&r.horizon===t));return [sel.role,sel.label,...rs.map(r=>r.brier_ipcw??'n.e.'),...rs.map(r=>r.auc_ipcw??'n.e.')];});
 row=table(s,row+1,['Sélection','Modèle','Brier 6 m ↓','Brier 12 m ↓','Brier 18 m ↓','Brier 24 m ↓','AUC 6 m ↑','AUC 12 m ↑','AUC 18 m ↑','AUC 24 m ↑'],values,[2,3,4,5,6,7,8,9])+2;
 report.push(`## ${name} — Brier IPCW`,'','| Modèle | 6 mois | 12 mois | 18 mois | 24 mois |','|---|---:|---:|---:|---:|',...values.map(r=>`| ${r[0]} : ${r[1]} | ${r.slice(2,6).map(v=>typeof v==='number'?v.toFixed(3):v).join(' | ')} |`),'');
}
const cl=sheet('Classes de durée',[19,49,12,12,13,15,17,14,14,15],100);cl.tabColor=navy;
text(cl,2,'Cinq classes exclusives de durée de survie',true);
text(cl,3,'≤6 mois ; >6–12 mois ; >12–18 mois ; >18–24 mois ; >24 mois. Prédiction = classe de probabilité maximale.');
text(cl,4,'Évaluation sur les seules classes connues. Censures avant 24 mois : indéterminées. Scores non corrigés de la censure.');
text(cl,6,'Effectifs uniques et classes observables',true);
row=table(cl,7,['Cohorte','≤6 mois','>6–12 mois','>12–18 mois','>18–24 mois','>24 mois','Indéterminée'],names.map(n=>[n,...classes.map(c=>d.counts.find(r=>r.cohorte===n&&r.classe===c).n),d.counts.find(r=>r.cohorte===n&&r.classe.startsWith('Indéterminée')).n]));
row+=2;
for(const name of names){text(cl,row,name+(name==='CPTAC'?' — durée provisoire':''),true);const rs=d.classes.filter(r=>r.cohorte===name);
 row=table(cl,row+1,['Sélection','Modèle','N total','Évaluables','Indéterminés','Exactitude','Exactitude équilibrée','F1 macro','Log-loss ↓','Brier 5 classes ↓'],rs.map(r=>[r.selection,r.libelle,r.n,r.evaluables,r.non_evaluables,r.accuracy,r.balanced_accuracy_5??'n.e.',r.macro_f1_5??'n.e.',r.log_loss,r.brier_multiclass]),[7,8,9],[5,6])+2;
}
const detail=sheet('Détail horizons',[16,49,11,10,12,12,12,12,13,13,13,13,13,13,13,13,13,13,13,14],100);
text(detail,2,'Scores, effectifs et erreurs à chaque horizon',true);
text(detail,3,'Seuil fixe décès = 1 − S(t) ≥ 0,5. Confusions : moyenne des effectifs par répétition ; N = patients uniques.');
text(detail,4,'Exactitude/sensibilité/spécificité : statuts connus uniquement, sans IPCW. Brier/AUC : correction de censure par entraînement.');
table(detail,6,['Cohorte','Modèle','Mois','N total','Évaluables','Indéterminés','Décès connus','Vivants connus','VP décès','VN survie','FP décès','FN décès','Exactitude','Équilibrée','Sensibilité','Spécificité','Brier IPCW','AUC IPCW','Écart-type Brier','Plis valides'],d.horizons.map(r=>[r.cohorte,r.libelle,r.horizon,r.n,r.evaluables,r.non_evaluables,r.deces,r.vivants,r.vp,r.vn,r.fp,r.fn,r.accuracy,r.balanced_accuracy??'n.e.',r.sensitivity??'n.e.',r.specificity??'n.e.',r.brier_ipcw,r.auc_ipcw,r.brier_ipcw_sd,`${r.brier_ipcw_plis_valides}/${r.plis_attendus}`]),[16,17,18],[12,13,14,15]);
detail.getRange('I7:L94').setNumberFormat('0.0');detail.freezePanes.freezeRows(6);const t=detail.tables.add('A6:T94',true,'ScoresHorizons');t.showFilterButton=true;
const cm=sheet('Confusions classes',[28,18,18,18,18,18,14],250);
text(cm,2,'Classes observées et classes prédites',true);
text(cm,3,'Lignes = classe observée. Colonnes = classe prédite. Diagonale = bonne classification. Moyennes par répétition.');
text(cm,4,'Les patients censurés avant 24 mois sont exclus de ces matrices. Valeurs fractionnaires possibles avec trois répétitions.');
row=6;
for(const sel of d.selection){text(cm,row,`${sel.cohort} — ${sel.role} — ${sel.label}`,true);const rs=conf.filter(r=>r.cohorte===sel.cohort&&r.modele===sel.model);
 const data=classes.map(ob=>{const v=classes.map(pr=>rs.find(r=>r.observed===ob&&r.predicted===pr).n);return [ob,...v,v.reduce((a,b)=>a+b,0)];});
 const start=row+1;row=table(cm,start,['Observé / prédit',...classes,'Total observé'],data);
 cm.getRangeByIndexes(start,1,5,6).setNumberFormat('0.0');
 for(let i=0;i<5;i++)cm.getCell(start+i,i+1).format.font={bold:true,color:'#14532D'};row+=2;
}
const method=[
 ['Portée','Survie globale, quatre cohortes. Les 22 sélections du chantier 1 restent figées : 6 Allemagne, 6 Chine, 5 BeatAML, 5 CPTAC. Aucun nouveau classement après examen des horizons.'],
 ['Horizon et classes','Les horizons sont 6, 12, 18, 24 mois. Cinq intervalles exclusifs : décès ≤6 ; décès >6 à ≤12 ; >12 à ≤18 ; >18 à ≤24 ; survie au-delà de 24 mois. La classe >24 ne signifie pas survie indéfinie.'],
 ['Probabilités de classes','P1=1−S(6) ; P2=S(6)−S(12) ; P3=S(12)−S(18) ; P4=S(18)−S(24) ; P5=S(24). Les probabilités sont positives et totalisent 1. Choix de classe par argmax, égalités résolues par le premier intervalle.'],
 ['Modèles','Extension des courbes de survie des modèles déjà sélectionnés. Ce n’est pas un nouvel entraînement de classifieurs ordinaires ignorant la censure. Les hyperparamètres ne sont pas optimisés pour les nouveaux horizons.'],
 ['Allemagne / BeatAML / CPTAC','Modèles et prétraitements sauvegardés réutilisés, sans réentraînement. Chaque patient est prédit uniquement par le modèle du pli dont il était exclu.'],
 ['Chine','Les checkpoints ne sauvegardaient pas les modèles. Prétraitements et modèles réentraînés sur les mêmes patients, avec les mêmes paramètres et graines, sans nouvelle recherche. Les probabilités 12/24 et risques reproduisent les archives dans la tolérance numérique.'],
 ['Validation','Trois répétitions × 5 plis pour Allemagne/Chine, une × 5 pour BeatAML/CPTAC. Sélection interne historique inchangée. Tous les ensembles entraînement/test sont disjoints.'],
 ['Brier IPCW','Erreur quadratique des probabilités de survie avec pondération de la censure. Distribution de censure apprise dans chaque entraînement. Censure administrative à 48 mois comme dans les analyses historiques. Plus faible = meilleur.'],
 ['AUC temporelle IPCW','AUC cumulative/dynamique à chaque horizon : décès jusqu’à t versus patients au-delà de t ; score = 1−S(t). Correction de la censure estimée sur l’entraînement. Plus élevée = meilleur classement.'],
 ['Agrégation horizons','Moyenne des cinq plis, puis moyenne des répétitions, comme au chantier 1. Écart-type sur les trois moyennes répétées, ou sur les cinq plis si une seule répétition ; ce n’est pas un IC95 %. Les confusions sont sommées par répétition puis moyennées.'],
 ['Scores sur statuts connus','Seuil décès ≥0,5 fixé à l’avance, sans optimisation sur les tests. Les censures antérieures à l’horizon sont exclues et comptées. Exactitude, sensibilité et spécificité ainsi calculées ne sont pas corrigées de la censure.'],
 ['Censure des classes','Un décès ≤24 mois permet d’identifier l’intervalle. Un suivi ≥24 sans décès ≤24 identifie la classe >24. Une censure avant 24 laisse la classe inconnue, même si certains intervalles précoces sont exclus.'],
 ['Scores cinq classes','Calcul sur toutes les prédictions hors entraînement de la répétition dont la classe est connue, puis moyenne des répétitions. Exactitude équilibrée = moyenne des rappels des cinq classes. Brier multiclasse = moyenne de la somme des cinq erreurs carrées, échelle 0 à 2. Ces scores ne sont pas corrigés de la censure.'],
 ['Classes rares','Une classe absente rend l’exactitude équilibrée et le F1 macro à cinq classes non estimables. Les effectifs observables sont affichés ; une classe peu représentée limite la précision.'],
 ['Comparaisons','Comparer des modèles au même horizon dans la même cohorte. Une baisse de Brier à 6 mois relativement à 24 mois ne prouve pas une amélioration du modèle : prévalence et difficulté changent avec l’horizon.'],
 ['Limites','Sélection des modèles après analyses antérieures, cohortes hétérogènes et absence de validation prospective. CPTAC conserve sa définition temporelle provisoire. Le traitement fourni des lots et imputations reste une limite des sources.'],
 ['Vérifications','12 698 prédictions, 230 couples modèle/pli reproduits, 88 lignes horizon, 22 lignes cinq classes. Tous les Brier à 12/24 mois correspondent au chantier 1. Aucune métrique IPCW non estimable.'],
 ['Fichiers','predictions_horizons.csv : probabilités individuelles et classes (−1 = indéterminée). metrics_par_pli.csv, comparaison_horizons.csv, comparaison_classes.csv, classes_confusions.csv et effectifs_classes.csv : résultats. verification.json : contrôles et empreintes des sources.'],
 ['Reproduction','run_horizons.py [racine_du_projet] dans l’environnement ML .venv du projet ; prepare_confusions.py ; build_horizons.mjs avec le runtime Artifact Tool. Les fichiers sources restent inchangés.'],
 ['Racine sources',d.root]
];
const m=sheet('Méthode',[30,135],32);text(m,2,'Protocole des horizons et des classes',true);table(m,5,['Sujet','Définition'],method);m.getRange('B6:B25').format.wrapText=true;m.getRange('A6:B25').format.rowHeight=66;
report.push('## Effectifs des classes','','| Cohorte | ≤6 | >6–12 | >12–18 | >18–24 | >24 | Indéterminés |','|---|---:|---:|---:|---:|---:|---:|',...names.map(n=>`| ${n} | ${[...classes,'Indéterminée (censure avant 24 mois)'].map(c=>d.counts.find(r=>r.cohorte===n&&r.classe===c).n).join(' | ')} |`),'','## Méthode et limites','',...method.map(([k,v])=>`- **${k}** : ${v}`));
await fs.writeFile(new URL('SYNTHESE_CHANTIER_3.md',import.meta.url),report.join('\n'),'utf8');
wb.recalculate();console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!',options:{useRegex:true,maxResults:20},summary:'Erreurs finales'})).ndjson);
const x=await SpreadsheetFile.exportXlsx(wb);await x.save(`${out}Survie_horizons_et_categories.xlsx`);
for(const [name,range,file] of [['Comparaison horizons','A1:J24','horizons_1'],['Comparaison horizons','A25:J46','horizons_2'],['Classes de durée','A1:J24','classes'],['Détail horizons','A1:T13','detail'],['Confusions classes','A1:G22','confusions'],['Méthode','A1:B12','methode']]){const p=await wb.render({sheetName:name,range,scale:1,format:'png'});await fs.writeFile(`${out}${file}.png`,new Uint8Array(await p.arrayBuffer()));}
console.log('Export terminé.');
