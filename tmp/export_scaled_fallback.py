"""Streaming fallback: artifact-tool export failed with Invalid string length."""
from pathlib import Path
import json,datetime,math
import xlsxwriter
root=Path(__file__).resolve().parents[1]
p=json.loads((root/'tmp/scaled_payload.json').read_text(encoding='utf8'))
dest=root/'données allemandes/données scalées/Allemagne_decouverte_proteome_standardise.xlsx'
wb=xlsxwriter.Workbook(dest,{'constant_memory':True,'strings_to_formulas':False,'strings_to_urls':False})
header=wb.add_format({'bold':True,'font_color':'white','bg_color':'#233B5D','font_name':'Arial','font_size':10,'text_wrap':True,'valign':'vcenter'})
numeric=wb.add_format({'num_format':'0.0000','font_name':'Arial','font_size':10})
integer=wb.add_format({'num_format':'0','font_name':'Arial','font_size':10})
text=wb.add_format({'font_name':'Arial','font_size':10,'text_wrap':True,'valign':'vcenter'})
date=wb.add_format({'num_format':'yyyy-mm-dd','font_name':'Arial','font_size':10})
for name,key,start in [('Proteome standardise','scaled',4),('Proteome impute log2','raw',4),('Clinique','clinical',None)]:
    s=wb.add_worksheet(name);s.hide_gridlines(2)
    rows=p[key];s.set_column(0,len(rows[0])-1,15);s.set_column(0,3,25)
    if key=='scaled':s.set_column(4,6,20)
    if key=='clinical':s.set_column(6,6,48)
    s.freeze_panes(1,1 if key=='clinical' else 2)
    s.autofilter(0,0,len(rows)-1,len(rows[0])-1)
    for i,row in enumerate(rows):
        if i==0:s.set_row(0,44)
        else:
            widths=[25]*4 if key!='clinical' else [25,25,25,25,15,15,48]
            lines=max([math.ceil(len(str(v))/max(10,widths[j]-2)) for j,v in enumerate(row[:len(widths)]) if v is not None]+[1])
            s.set_row(i,max(18,lines*14))
        for j,v in enumerate(row):
            if i==0:s.write(i,j,v,header)
            elif isinstance(v,dict):s.write_datetime(i,j,datetime.datetime.fromisoformat(v['date']),date)
            elif isinstance(v,(float,int)):
                f=integer if key=='scaled' and j==6 else numeric if start is not None and j>=start else None
                s.write_number(i,j,v,f)
            else:s.write(i,j,v,text)
    print(name,len(rows)-1,flush=True)
notes=[['Champ','Description'],['Objet','Cohorte allemande de découverte. Données de travail issues du protéome imputé publié.'],
['Effectifs','177 patients ; 5 207 groupes protéiques. Aucun patient exclu de cet export.'],
['Source','Data S1 Discovery Cohort.xlsx ; feuilles Imputed Proteome et Clinical Characteristics.'],
['Échelle source','Valeurs déjà en log2. Aucun nouveau logarithme ni retour aux intensités.'],
['Transformation','z = (x - moyenne de la protéine) / écart-type de la protéine.'],
['Écart-type','Écart-type population : variance divisée par n (ddof=0), comme StandardScaler.'],
['Population de centrage','Les 177 patients de découverte, indépendamment de leur survie ou rémission.'],
['Lecture','0 = moyenne de la cohorte ; +1 = un écart-type au-dessus. Valeurs non bornées à [0,1] ou [-1,1].'],
['Paramètres','Colonnes E à G de Proteome standardise : moyenne log2, écart-type log2 et indicateur de protéine constante.'],
['Constantes','Aucune protéine constante. Convention prévue : z=0 et indicateur=1 si écart-type nul.'],
['Organisation','Une ligne par groupe protéique ; colonnes patients reliées à Clinique par ID. Annotations conservées sans fusion.'],
['Export','Valeurs numériques calculées sans arrondi ; affichage protéomique à quatre décimales. Export statique, sans recalcul automatique.'],
['Évaluation prédictive','Utiliser Proteome impute log2 et recalculer le scaling dans chaque apprentissage. Ne pas évaluer un modèle à partir du scaling global.'],
['Validation allemande','Les 75 patients de validation ne sont pas inclus. Leur harmonisation SILAC reste à définir avant application du modèle.'],
['Clinique','Sexe, âge, ELN, survie et CR1 conservés. Aucune nouvelle cible binaire ni recodification clinique dans cet export.'],
['Qualité','F11, F86 et F132 sont conservés ; exclusions provisoires des analyses précédentes à réexaminer.'],
['Reproductibilité','Empreinte SHA-256 de la source : '+p['source_sha256']],['Date','2026-10-31']]
s=wb.add_worksheet('Methode');s.hide_gridlines(2);s.set_column(0,0,28);s.set_column(1,1,105)
for i,row in enumerate(notes):s.set_row(i,44);s.write_row(i,0,row,header if i==0 else text)
wb.close()
print(dest,flush=True)
