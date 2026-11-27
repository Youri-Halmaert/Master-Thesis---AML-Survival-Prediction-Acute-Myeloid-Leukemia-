from pathlib import Path
import sys, json, textwrap

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
FIG = OUT / 'figures'
FIG.mkdir(exist_ok=True)

def audit():
    import pandas as pd
    import numpy as np
    s1 = ROOT / 'Data S1 Discovery Cohort.xlsx'
    c = pd.read_excel(s1, sheet_name='Clinical Characteristics')
    c.columns = c.columns.str.strip()
    v = pd.read_excel(ROOT / 'Data S3 Validation Cohort.xlsx', sheet_name='Clinical Characteristics')
    v.columns = v.columns.str.strip()
    raw = pd.read_excel(s1, sheet_name='Unimputed Proteome', keep_default_na=False)
    imp = pd.read_excel(s1, sheet_name='Imputed Proteome', keep_default_na=False)
    ids = c.ID.tolist()
    x = raw.iloc[1:].set_index('PG.ProteinAccessions')[ids].apply(pd.to_numeric, errors='coerce')
    y = imp.iloc[1:].set_index('PG.ProteinAccessions')[ids].apply(pd.to_numeric, errors='coerce')
    miss = x.isna().mean(axis=1)
    abundance = x.median(axis=1)
    bins = [-.001, 0, .05, .2, .5, 1]
    bands = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = (miss > lo) & (miss <= hi)
        bands.append({'n': int(sel.sum()), 'n_abundance': int(abundance[sel].notna().sum()),
                      'median': float(abundance[sel].median())})
    patient_missing = (x.isna().mean()*100).sort_values()
    times = c['OS [months]'].astype(float)
    events = c['Death Event'].astype(int)
    survival, km_t, km_s = 1., [0.], [1.]
    for t in sorted(times[events.eq(1)].unique()):
        survival *= 1 - int(((times == t) & events.eq(1)).sum()) / int((times >= t).sum())
        km_t.append(float(t)); km_s.append(float(survival))
    km_t.append(float(times.max())); km_s.append(float(survival))
    horizons = [0, 12, 24, 36, 60]
    risk = [int((times >= t).sum()) for t in horizons]
    rfs = []
    for group in ['CR1', 'no CR1']:
        z = c[c.CR1.eq(group)]
        rfs.append({'group': group, 'n': len(z), 'observed': int(z['RFS [months]'].notna().sum())})
    flt = []
    for group in ['ITD', 'WT', 'TKD']:
        z = c[c.FLT3.eq(group)]
        flt.append({'group': group, 'n': len(z), 'observed': int(z['FLT3ITD VAF'].notna().sum())})
    vals = c.loc[c['FLT3ITD VAF'].notna(), ['ID', 'FLT3ITD VAF']].sort_values('FLT3ITD VAF')
    categories = ['Favorable', 'Intermediate', 'Adverse']
    d = {'n': len(c), 'deaths': int(events.sum()), 'censored': int(events.eq(0).sum()),
         'km_time': km_t, 'km_survival': km_s, 'horizons': horizons, 'at_risk': risk,
         'censored_before': {str(t): int((events.eq(0) & (times < t)).sum()) for t in [12,24,36]},
         'n_proteins': len(x), 'n_imputed': len(y), 'missing_pct': float(x.isna().mean().mean()*100),
         'missing_without_3_pct': float(x.drop(columns=['F11','F86','F132']).isna().mean().mean()*100),
         'all_missing': int(x.isna().all(axis=1).sum()),
         'patient_missing': patient_missing.to_dict(), 'bands': bands,
         'imputed_above20': int(miss.reindex(y.index).gt(.2).sum()),
         'raw_80': int(miss.le(.2).sum()), 'gene_empty': int(raw.iloc[1:]['PG.Genes'].eq('').sum()),
         'rfs': rfs, 'flt': flt, 'vaf': vals.to_dict('records'),
         'age_medians': [float(c['Age at Diagnosis [Years]'].median()),float(v['Age at Diagnosis [Years]'].median())],
         'eln_discovery': [int(c.ELN2017.eq(k).sum()) for k in categories]+[int(c.ELN2017.isna().sum())],
         'eln_validation': [int(v.ELN.eq(k).sum()) for k in categories]+[int(v.ELN.isna().sum())],
         'n_validation': len(v), 'deaths_validation': int(v['Death Event'].sum()),
         'validation_min_age': float(v['Age at Diagnosis [Years]'].min()),
         'clinical_columns': list(c.columns)}
    assert d['n'] == 177 and d['deaths'] == 67 and d['censored'] == 110
    assert d['n_proteins'] == 6536 and d['n_imputed'] == 5207
    assert d['imputed_above20'] == 184 and sum(d['eln_validation']) == 75
    (OUT/'verified_data.json').write_text(json.dumps(d, indent=2), encoding='utf-8')
    print('Verified original workbooks; saved figure inputs.', flush=True)

SECTIONS = [
 ('Survival follow-up and censoring', '01_survival_followup.png', [
  '177 patients: 67 observed deaths and 110 censored observations. Overall-survival duration and death status are available for all patients.',
  'Censored observations remain usable in survival analysis. However, 29 patients are censored before 24 months; only 26 patients remain at risk at 60 months.',
  'Request: updated follow-up, last-contact dates and reasons for follow-up ending. Administrative censoring and loss to follow-up should be distinguished.']),
 ('Missing protein measurements', '02_protein_missingness.png', [
  'Missing measurements account for 14.99% of the non-imputed matrix and 14.06% after removing F11, F86 and F132.',
  'Protein groups with more missing measurements generally have lower median observed abundance. This is consistent with detection-limit effects, but does not establish the cause of each missing value.',
  'Discussion: assess sensitivity to filtering and imputation. A missing measurement must not automatically be interpreted as biological absence.']),
 ('Published preprocessing needs reconciliation', '03_preprocessing.png', [
  'The workbook contains 6,536 non-imputed protein groups; the article reports discovery-cohort coverage of 6,522 proteins. Counting and annotation conventions need reconciliation.',
  'The published imputed matrix contains 5,207 groups, including 184 with more than 20% missing measurements in the supplied non-imputed matrix.',
  'Request: the exact filtering denominator, normalization and imputation code. These discrepancies require clarification; they do not by themselves establish an error.']),
 ('Structural missingness and ambiguous units', '04_conditional_missingness.png', [
  'RFS is available for 124 of 125 patients achieving CR1 and for none of the 52 patients without CR1. The article defines RFS only among patients achieving complete remission.',
  'FLT3ITD VAF is available for 37 of 38 ITD patients; no values are recorded for WT or TKD patients. Most blanks therefore occur outside the ITD group.',
  'Five recorded values exceed 1, reaching 8.6. Confirm whether this variable represents a fraction, percentage or allelic ratio before using it. Request a data dictionary.']),
 ('Clinical information and sample quality', '05_information_gaps.png', [
  'The article describes blood counts and post-enrichment sample purity, but the clinical sheet does not contain WBC count, platelet count, haemoglobin or patient-level post-enrichment purity.',
  'Diagnostic marrow blast percentage is available, but it is not the same measurement as post-enrichment purity. The article reports a purity inclusion threshold above 75%.',
  'HSCT, CR1 and day-15 response are recorded, but HSCT dates are absent from this sheet. Post-treatment information is not available for prediction at diagnosis.',
  'Request: available baseline blood counts, sample-quality metadata and treatment dates. Mutation information already exists in the PanelSeq I and II sheets.']),
 ('Event count and the modelling objective', '06_modelling_scope.png', [
  'There are 6,536 non-imputed protein groups, 177 patients and 67 observed deaths. After the three provisional exclusions, 174 patients and 66 deaths remain.',
  'This high-dimensional setting makes model complexity, feature-selection stability and independent evaluation central issues. Adding variables alone does not add outcome information.',
  'The article classifier predicts Mito versus non-Mito status; the project question concerns survival prediction. These are different prediction targets.',
  'Request: patient-level subtype labels and the original classifier procedure if subtype reproduction is an objective; more independent patients with adequate follow-up for predictive validation.']),
 ('Validation cohort comparability', '07_cohort_comparison.png', [
  'Discovery: 177 patients, 67 deaths, median age 58.4 years. Validation: 75 patients, 31 deaths, median age 46 years.',
  'The validation cohort was deliberately restricted to selected genetic subtypes. Its ELN distribution differs strongly from the discovery cohort.',
  'Discovery samples were measured label-free; validation samples used Super-SILAC. The article reports treatment periods of 2012-2019 and 1997-2009, respectively. Direct pooling needs justification.',
  'Clarify two source discrepancies: validation minimum age is 17 in the workbook versus 18 in the article; one ELN value is missing in the workbook, while Table 1 reports one adverse-risk patient. Do not fill either value by assumption.'])
]

def render():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.ticker import PercentFormatter
    d=json.loads((OUT/'verified_data.json').read_text())
    navy, blue, teal, amber, red, grey = '#18344D','#2878B5','#168C87','#E0A43A','#C64E58','#8995A3'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':navy,'text.color':navy,'axes.titleweight':'bold','figure.facecolor':'#FAFBFD',
                         'axes.facecolor':'#FAFBFD','savefig.facecolor':'#FAFBFD'})
    def start(title, sub, n=2):
        fig,ax=plt.subplots(1,n,figsize=(14,7.6),squeeze=False)
        fig.subplots_adjust(left=.09,right=.96,bottom=.22,top=.73,wspace=.38)
        fig.suptitle(title,x=.055,y=.96,ha='left',fontsize=22,fontweight='bold')
        fig.text(.055,.875,sub,fontsize=12,va='top')
        return fig,ax[0]
    def save(fig, i, source, note=''):
        fig.text(.055,.105,note,fontsize=10,va='top',linespacing=1.5)
        fig.text(.055,.025,source,fontsize=9,color='#526679',va='bottom')
        fig.savefig(FIG/SECTIONS[i-1][1],dpi=160)
        plt.close(fig)

    fig,ax=start('01  |  Censored patients still contribute information',
                 'Discovery cohort: 177 patients. The curve uses recorded OS duration and death status; no extrapolation.')
    ax[0].barh(['Observed death','Censored'],[d['deaths'],d['censored']],color=[red,blue])
    for j,n in enumerate([d['deaths'],d['censored']]): ax[0].text(n+2,j,f'{n} ({n/177:.1%})',va='center')
    ax[0].set_xlim(0,145); ax[0].set_xlabel('Patients'); ax[0].set_title('Recorded outcome status',loc='left')
    ax[0].tick_params(axis='y',labelsize=9)
    ax[1].step(d['km_time'],np.array(d['km_survival'])*100,where='post',color=blue,lw=2.5)
    ax[1].set(xlim=(0,96),ylim=(0,105),xlabel='Months since diagnosis',ylabel='Kaplan-Meier survival (%)')
    ax[1].set_title('Observed follow-up supports shorter horizons',loc='left',fontsize=12)
    ax[1].set_xticks(d['horizons']); ax[1].grid(axis='y',alpha=.18)
    ax[1].text(0,-.25,'At risk:  '+ '  |  '.join(f'{t}m: {n}' for t,n in zip(d['horizons'],d['at_risk'])),transform=ax[1].transAxes,fontsize=9)
    save(fig,1,'Source: Data S1, Clinical Characteristics. Kaplan-Meier estimate calculated from original patient records.',
         '29 patients are censored before 24 months. Only 26 remain at risk at 60 months.\nDiscussion: request updated follow-up and distinguish administrative censoring from loss to follow-up.')

    fig,ax=start('02  |  Missingness extends beyond three samples',
                 f"Missing measurements: {d['missing_pct']:.2f}% overall; {d['missing_without_3_pct']:.2f}% after excluding F11, F86 and F132.")
    vals=list(d['patient_missing'].values()); names=list(d['patient_missing'])
    ax[0].bar(range(len(vals)),vals,width=1,color=[red if n in ['F11','F86','F132'] else blue for n in names])
    for n in ['F11','F86','F132']:
        j=names.index(n); ax[0].annotate(f'{n}: {vals[j]:.1f}%',(j,vals[j]),xytext=(-80,10 if n=='F86' else 2),textcoords='offset points',fontsize=10,arrowprops={'arrowstyle':'-','color':grey})
    ax[0].set(xlabel='Patients sorted by missingness (177)',ylabel='Missing protein measurements (%)',ylim=(0,105)); ax[0].set_xticks([])
    ax[0].set_title('Patient-level missingness',loc='left')
    labels=['0%','>0-5%','>5-20%','>20-50%','>50%']
    heights=[b['median'] for b in d['bands']]
    ax[1].bar(labels,heights,color=teal)
    for j,(h,b) in enumerate(zip(heights,d['bands'])): ax[1].text(j,h+.3,f'{h:.2f}\nn={b["n_abundance"]}',ha='center',fontsize=9)
    ax[1].set(ylim=(0,23.5),xlabel='Missing measurements per protein group',ylabel='Median of group median observed intensities (log2)')
    ax[1].set_title('Lower observed abundance in groups with more gaps',loc='left',fontsize=11)
    save(fig,2,'Source: Data S1, Unimputed Proteome. Six all-missing groups have no observed-abundance summary.',
         'The abundance comparison is descriptive. It is consistent with detection-limit effects, but does not establish why each value is missing.')

    fig,ax=start('03  |  Reconcile the workbook with preprocessing methods',
                 'Article excerpt: "first filtered to 80% valid values."  (PDF p. 25, printed p. e7, Proteome data imputation)')
    nums=[6522,d['n_proteins']]
    ax[0].bar(['Article coverage','Non-imputed workbook'],nums,color=[grey,blue])
    for j,n in enumerate(nums):ax[0].text(j,n+100,f'{n:,}',ha='center',fontweight='bold')
    ax[0].set(ylim=(0,7600),ylabel='Reported proteins / workbook protein groups')
    ax[0].set_title('Counting difference: 14',loc='left')
    valid=d['n_imputed']-d['imputed_above20']
    ax[1].barh(['Published imputed matrix'],[valid],color=teal,label=f'{valid:,}: at least 80% observed')
    ax[1].barh(['Published imputed matrix'],[d['imputed_above20']],left=[valid],color=amber,label=f'{d["imputed_above20"]}: below 80% observed')
    ax[1].set_xlim(0,5700); ax[1].set_xlabel('Protein groups (5,207 total)');ax[1].set_yticks([])
    ax[1].set_title('Completeness in the supplied non-imputed matrix',loc='left',fontsize=11)
    ax[1].legend(loc='upper left',bbox_to_anchor=(0,-.18),frameon=False,fontsize=10)
    save(fig,3,'Sources: Data S1, Unimputed / Imputed Proteome; Jayavelu et al. (2022), PDF pp. 3 and 25.',
         'The 80% check uses all 177 supplied patient columns. Request the original filtering denominator and code.\nThese differences need explanation; they do not establish a processing error.')

    fig,ax=start('04  |  Not all blank cells mean missing information',
                 'Conditional availability and the recorded FLT3ITD VAF values, directly from the clinical sheet.')
    rows=d['rfs']+d['flt']; labels=['RFS | CR1','RFS | no CR1','VAF | ITD','VAF | WT','VAF | TKD']
    yloc=np.arange(5)
    present=[r['observed'] for r in rows]; blank=[r['n']-r['observed'] for r in rows]
    ax[0].barh(yloc,present,color=teal,label='Recorded');ax[0].barh(yloc,blank,left=present,color='#DCE3EA',label='Blank')
    for j,r in enumerate(rows):ax[0].text(r['n']+2,j,f'{r["observed"]}/{r["n"]} recorded',va='center',fontsize=10)
    ax[0].set_yticks(yloc,labels);ax[0].invert_yaxis();ax[0].set(xlim=(0,187),xlabel='Patients')
    ax[0].legend(frameon=False,loc='lower right');ax[0].set_title('Availability depends on clinical context',loc='left',fontsize=12)
    vaf=[r['FLT3ITD VAF'] for r in d['vaf']]
    ax[1].scatter(range(1,len(vaf)+1),vaf,color=[red if z>1 else blue for z in vaf],s=32)
    ax[1].axhline(1,color=grey,ls='--',lw=1)
    offsets={'F36':(-45,-16),'F161':(-38,20),'F85':(-48,0),'F4':(-15,24),'F57':(-35,8)}
    for j,r in enumerate(d['vaf']):
        if r['FLT3ITD VAF']>1:ax[1].annotate(r['ID'],(j+1,r['FLT3ITD VAF']),xytext=offsets[r['ID']],textcoords='offset points',fontsize=9,arrowprops={'arrowstyle':'-','color':grey,'lw':.7})
    ax[1].set(xlabel='Recorded values sorted by size (37)',ylabel='Recorded FLT3ITD VAF value',ylim=(0,9.7));ax[1].set_title('Five values exceed 1; maximum 8.6',loc='left')
    save(fig,4,'Sources: Data S1, Clinical Characteristics; article PDF p. 23 (printed p. e5), RFS definition.',
         'RFS is defined among patients who achieved complete remission. Confirm the meaning and units of FLT3ITD VAF; do not rescale by assumption.')

    fig,ax=start('05  |  Ask for specific clinical and technical metadata',
                 'Article sample inclusion criterion: "purity >75%"  (PDF p. 23, printed p. e5, Patient samples)',n=1)
    ax=ax[0];ax.axis('off')
    table=[['Diagnostic marrow blast percentage','Recorded','Baseline clinical measurement'],
           ['Post-enrichment sample purity','Not in clinical sheet','Different from diagnostic blast percentage'],
           ['WBC, platelets, haemoglobin','Not in clinical sheet','Described as collected in article methods'],
           ['Allogeneic HSCT status','Recorded','Treatment received after diagnosis'],
           ['HSCT date','Not in clinical sheet','Needed to describe treatment timing'],
           ['CR1 and day-15 response','Recorded; day-15 has 3 blanks','Post-treatment information'],
           ['Mutation data','PanelSeq I / II sheets','Already present; requires interpretation']]
    tbl=ax.table(cellText=table,colLabels=['Information','Availability in Data S1','Interpretation'],cellLoc='left',colLoc='left',loc='center',colWidths=[.30,.25,.45])
    tbl.auto_set_font_size(False);tbl.set_fontsize(11);tbl.scale(1,2.1)
    for (r,col),cell in tbl.get_celld().items():
        cell.set_edgecolor('white')
        if r==0:cell.set_facecolor(navy);cell.get_text().set_color('white');cell.get_text().set_weight('bold')
        else:cell.set_facecolor('#EAF1F7' if r%2 else '#F2F5F8')
    save(fig,5,'Sources: Data S1, clinical and PanelSeq sheet schemas; article PDF p. 23 (printed p. e5).',
         'Availability statements refer to the supplied clinical sheet, except where another sheet is explicitly named.\nDiscussion: request available blood counts, sample-quality metadata and treatment dates.')

    fig,ax=start('06  |  Many predictors, relatively few observed deaths',
                 'Counts describe the supplied discovery data. They are not a calculated sample-size requirement.',n=1)
    ax=ax[0];ax.axis('off')
    for xpos,num,label,col in zip([.02,.36,.70],['6,536','177','67'],['Protein groups','Patients','Observed deaths'],[blue,teal,red]):
        ax.add_patch(plt.Rectangle((xpos,.44),.28,.53,transform=ax.transAxes,color=col,alpha=.10))
        ax.text(xpos+.14,.78,num,transform=ax.transAxes,fontsize=42,ha='center',fontweight='bold',color=col)
        ax.text(xpos+.14,.57,label,transform=ax.transAxes,fontsize=15,ha='center')
    ax.text(.02,.27,'After excluding F11, F86 and F132: 174 patients and 66 deaths.',transform=ax.transAxes,fontsize=14)
    ax.text(.02,.06,'Article target: Mito / non-Mito classification     |     Project target: overall-survival prediction',transform=ax.transAxes,fontsize=13,fontweight='bold')
    save(fig,6,'Sources: Data S1, clinical and non-imputed proteome sheets; article PDF p. 30 (printed p. e12).',
         'Article excerpt: "classifying patients into Mito or Non-Mito" (Machine learning-based patient classification).\nDiscussion: assess feature stability, limit model complexity and obtain independent validation data.')

    fig,ax=start('07  |  Validation involves a different patient mix',
                 'Discovery: n=177, 67 deaths. Validation: n=75, 31 deaths. One validation ELN entry is missing.')
    ax[0].bar(['Discovery','Validation'],d['age_medians'],color=[blue,teal])
    for j,n in enumerate(d['age_medians']):ax[0].text(j,n+1,f'{n:.1f}',ha='center',fontweight='bold')
    ax[0].set(ylim=(0,75),ylabel='Median age at diagnosis (years)');ax[0].set_title('Age distribution summary',loc='left')
    base=np.zeros(2)
    for j,(label,col) in enumerate(zip(['Favorable','Intermediate','Adverse','Missing'],[teal,blue,red,grey])):
        counts=np.array([d['eln_discovery'][j],d['eln_validation'][j]])
        pct=counts/np.array([177,75])*100
        ax[1].barh(['Discovery','Validation'],pct,left=base,color=col,label=label)
        for row,(p,n) in enumerate(zip(pct,counts)):
            if p>5:ax[1].text(base[row]+p/2,row,f'{p:.1f}%\n(n={n})',ha='center',va='center',color='white',fontsize=10)
        base+=pct
    ax[1].set(xlim=(0,100),xlabel='Patients (%)');ax[1].invert_yaxis();ax[1].set_title('Recorded ELN categories',loc='left')
    ax[1].legend(frameon=False,bbox_to_anchor=(.5,-.18),loc='upper center',ncol=2,fontsize=10)
    save(fig,7,'Sources: Data S1 / Data S3, Clinical Characteristics; article PDF pp. 11, 23-24.',
         'Article: discovery treated in 2012-2019 (label-free); validation in 1997-2009 (Super-SILAC), with selected genetic subtypes.\nValidation ELN: favorable 49, intermediate 25, adverse 0 recorded, missing 1. Do not infer the missing category.')
    print('Created seven data-based figures.',flush=True)

def package():
    from reportlab.pdfgen import canvas
    from reportlab.lib.colors import HexColor
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    fontdir=Path('C:/Windows/Fonts')
    pdfmetrics.registerFont(TTFont('Arial',str(fontdir/'arial.ttf')))
    pdfmetrics.registerFont(TTFont('Arial-Bold',str(fontdir/'arialbd.ttf')))
    pdf=OUT/'Monday_meeting_data_quality_briefing.pdf'
    w,h=841.89,595.28
    cv=canvas.Canvas(str(pdf),pagesize=(w,h))
    cv.setTitle('Project meeting | Data quality and additional data | 19 October 2026')
    for i,(title,name,bullets) in enumerate(SECTIONS,1):
        cv.setFillColor(HexColor('#FAFBFD'));cv.rect(0,0,w,h,fill=1,stroke=0)
        cv.drawImage(str(FIG/name),20,h-425,width=802,height=435.37,preserveAspectRatio=True,anchor='c')
        yy=153
        for bullet in bullets:
            lines=textwrap.wrap(bullet,137)
            cv.setFillColor(HexColor('#18344D'));cv.setFont('Arial',10)
            cv.drawString(30,yy,'\u2022')
            for line in lines:cv.drawString(43,yy,line);yy-=12.5
            yy-=5
        cv.setFont('Arial',8);cv.setFillColor(HexColor('#526679'))
        cv.drawString(30,13,'Supervisor meeting | 19 October 2026 | Sources unchanged; charts calculated from supplied workbooks.')
        cv.drawRightString(w-30,13,f'{i} / 7')
        cv.showPage()
    cv.save()
    md=['# Data quality and additional data','Supervisor meeting - Monday, 19 October 2026','',
        'All numerical illustrations are calculated from the supplied original workbooks. Article excerpts are verbatim; PDF page numbers count from the first page of the supplied PDF. Discussion points are recommendations, not observed data.','']
    for i,(title,name,bullets) in enumerate(SECTIONS,1):
        md += [f'## {i}. {title}',''] + ['- '+b for b in bullets] + ['',f'![{title}](figures/{name})','']
    md += ['## Source files','', '- Data S1 Discovery Cohort.xlsx: Clinical Characteristics, Unimputed Proteome, Imputed Proteome, PanelSeq I and II.',
           '- Data S3 Validation Cohort.xlsx: Clinical Characteristics.',
           '- Jayavelu et al., The proteogenomic subtypes of acute myeloid leukemia, Cancer Cell (2022), DOI: 10.1016/j.ccell.2022.02.006.',
           '', '## Priorities for discussion','',
           '- Clarify the data dictionary and preprocessing code.',
           '- Request updated follow-up and available clinical / sample-quality metadata.',
           '- Agree whether the main objective is subtype reproduction, prognostic association or individual survival prediction.',
           '- Preserve independent validation and establish compatibility before pooling cohorts.']
    (OUT/'English_meeting_notes.md').write_text('\n'.join(md),encoding='utf-8')
    import zipfile
    with zipfile.ZipFile(OUT/'meeting_figures_and_notes.zip','w',zipfile.ZIP_DEFLATED) as z:
        z.write(OUT/'English_meeting_notes.md','English_meeting_notes.md')
        z.write(pdf,pdf.name)
        for f in sorted(FIG.glob('*.png')):z.write(f,'figures/'+f.name)
    print('Created PDF, English bullet-point notes and ZIP.',flush=True)

if __name__=='__main__':
    {'audit':audit,'render':render,'package':package}[sys.argv[1]]()
