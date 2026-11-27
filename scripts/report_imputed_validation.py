"""Read completed experiment, verify locks/predictions, and build the report."""
from pathlib import Path
import sys,json,os
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.jupyter_runtime/matplotlib'))
import joblib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve,confusion_matrix
from lifelines.utils import concordance_index
from src.aml_imputed_validation import directory,digest,KINDS,CONFIG,cr1

OUT=directory(ROOT)
LABEL={'clinical':'Clinique','proteomic':'Protéines','combined':'Combiné','null':'Sans prédicteurs'}
COLORS={'clinical':'#245A81','proteomic':'#A76C30','combined':'#357858','null':'#888888'}

def table(frame):
    cols=list(frame.columns)
    def fmt(v):return f'{v:.3f}' if isinstance(v,(float,np.floating)) else str(v)
    return '| '+' | '.join(cols)+' |\n| '+' | '.join(['---']*len(cols))+' |\n'+'\n'.join('| '+' | '.join(fmt(v) for v in row)+' |' for row in frame.itertuples(index=False,name=None))

def verify():
    lock=json.loads((OUT/'model_lock.json').read_text(encoding='utf8'));plock=json.loads((OUT/'prediction_lock.json').read_text(encoding='utf8'))
    receipt=json.loads((OUT/'external_receipt.json').read_text(encoding='utf8'))
    if 'recovery_script_sha256' in receipt:
        assert receipt['recovery_script_sha256']==digest(ROOT/'scripts/resume_external_scoring.py')
    assert lock['model_sha256']==digest(OUT/'final_models.joblib')==plock['model_sha256']
    assert lock['code_sha256']==digest(ROOT/'src/aml_imputed_validation.py')
    assert lock['protocol_sha256']==digest(OUT/'protocol.json')
    assert plock['survival_predictions_sha256']==digest(OUT/'survie_validation_predictions_sans_issues.csv')
    assert plock['remission_predictions_sha256']==digest(OUT/'remission_validation_predictions_sans_issues.csv')
    assert lock['locked_utc']<=plock['predictions_frozen_utc']<=receipt['completed_utc']
    protocol=json.loads((OUT/'protocol.json').read_text(encoding='utf8'))
    assert protocol['inputs']['discovery_workbook']==digest(ROOT/'données allemandes/données scalées/Allemagne_decouverte_proteome_standardise.xlsx')
    assert protocol['inputs']['external_workbook']==digest(ROOT/'données allemandes/Data S3 Validation Cohort.xlsx')
    data=joblib.load(OUT/'prepared.joblib');bundle=joblib.load(OUT/'final_models.joblib');ids=set(data['clinical'].index)
    assert set(bundle['pre'].training_ids)==ids
    assert len(bundle['survival']['clinical'].coef_)==4
    assert bundle['remission']['clinical'].coef_.shape==(1,4)
    audit=json.loads((OUT/'audit_partitions.json').read_text(encoding='utf8'));covered=[]
    for fold in audit:
        a,b=set(fold['train_ids']),set(fold['test_ids']);assert not a&b and a|b==ids
        covered+=fold['test_ids']
        for inner in fold['inner']:
            ia,ib=set(inner['train_ids']),set(inner['test_ids'])
            assert not ia&ib and ia|ib==a and not (ia|ib)&b
    assert len(covered)==177 and set(covered)==ids
    for filename,n in [('survie_interne_predictions.csv',177),('remission_interne_predictions.csv',177),
                       ('survie_validation_predictions_sans_issues.csv',75),('remission_validation_predictions_sans_issues.csv',75)]:
        d=pd.read_csv(OUT/filename,keep_default_na=False);assert len(d)==n*4 and not d.duplicated(['ID','model']).any()
        for col in ['survival_12','survival_24','probability_CR1']:
            if col in d:assert d[col].between(0,1).all() and np.isfinite(d[col]).all()
        if 'survival_24' in d:assert (d.survival_24<=d.survival_12+1e-12).all()
    c=pd.read_csv(OUT/'clinique_validation_evaluation.csv').set_index('ID')
    r=pd.read_csv(OUT/'remission_validation_predictions_sans_issues.csv',keep_default_na=False)
    s=pd.read_csv(OUT/'survie_validation_predictions_sans_issues.csv',keep_default_na=False)
    rm=pd.read_csv(OUT/'remission_validation_metriques.csv',keep_default_na=False).set_index('model')
    sm=pd.read_csv(OUT/'survie_validation_metriques.csv',keep_default_na=False).set_index('model')
    confusion=[]
    for k in KINDS+['null']:
        rr=r[r.model.eq(k)].set_index('ID').loc[c.index];ss=s[s.model.eq(k)].set_index('ID').loc[c.index]
        assert np.isclose(np.mean((cr1(c)-rr.probability_CR1.to_numpy())**2),rm.loc[k,'brier'])
        assert np.isclose(concordance_index(c['OS [months]'],-ss.risk,c['Death Event']),sm.loc[k,'harrell_cindex'])
        tn,fp,fn,tp=confusion_matrix(cr1(c),rr.predicted_CR1,labels=[0,1]).ravel()
        confusion.append({'model':k,'true_no_CR1':int(tn),'false_CR1':int(fp),'false_no_CR1':int(fn),'true_CR1':int(tp)})
    pd.DataFrame(confusion).to_csv(OUT/'confusion_remission_validation.csv',index=False)
    result={'status':'passed','checks':['input/model/code/prediction hashes','chronology of freezes','patient separation in all folds',
        'all 177 OOF and 75 target predictions per model','sex included','probability bounds and survival monotonicity',
        'independent remission Brier and survival concordance'],'internal_predictions_per_task':708,'external_predictions_per_task':300}
    (OUT/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    return c,s,r,receipt,lock

def main():
    c,s,r,receipt,lock=verify()
    figdir=OUT/'figures';figdir.mkdir(exist_ok=True)
    si=pd.read_csv(OUT/'survie_interne_partitions.csv',keep_default_na=False);ri=pd.read_csv(OUT/'remission_interne_partitions.csv',keep_default_na=False)
    se=pd.read_csv(OUT/'survie_validation_metriques.csv',keep_default_na=False);re=pd.read_csv(OUT/'remission_validation_metriques.csv',keep_default_na=False)
    sicols=['uno_cindex_36','brier_12','brier_24'];ricols=['auc','brier','balanced_accuracy']
    sim=si.groupby('model')[sicols].mean().reindex(KINDS+['null']);rim=ri.groupby('model')[ricols].mean().reindex(KINDS+['null'])
    sim.to_csv(OUT/'survie_interne_resume.csv');rim.to_csv(OUT/'remission_interne_resume.csv')
    uncertain=pd.read_csv(OUT/'incertitude_validation.csv')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
    fig,axes=plt.subplots(1,3,figsize=(12,4.5))
    for ax,metric,title in zip(axes,sicols,['Classement du risque (Uno à 36 mois)','Erreur à 12 mois (Brier)','Erreur à 24 mois (Brier)']):
        for i,k in enumerate(KINDS):
            val=float(se.set_index('model').loc[k,metric]);ci=uncertain[(uncertain.task=='survival')&(uncertain.metric==metric)&(uncertain.comparison==k)].iloc[0]
            ax.plot([ci.low,ci.high],[i,i],color=COLORS[k],lw=2);ax.scatter(val,i,color=COLORS[k],s=45)
        ax.set_yticks(range(3),[LABEL[k] for k in KINDS]);ax.set_title(title,fontsize=10);ax.grid(axis='x',alpha=.2)
        if metric=='uno_cindex_36':ax.axvline(.5,color='gray',ls=':',lw=1)
    fig.suptitle('Validation allemande : 75 patients — modèles et harmonisation figés')
    fig.text(.5,.01,'Intervalles bootstrap conditionnels à 95 %. C-index : plus haut est mieux ; Brier : plus bas est mieux.',ha='center',fontsize=9)
    fig.tight_layout(rect=[0,.04,1,.92]);fig.savefig(figdir/'survie_validation.png');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10,4.5))
    for k in KINDS:
        rr=r[r.model.eq(k)].set_index('ID').loc[c.index];fpr,tpr,_=roc_curve(cr1(c),rr.probability_CR1)
        axes[0].plot(fpr,tpr,label=f'{LABEL[k]} (AUC {re.set_index("model").loc[k,"auc"]:.3f})',color=COLORS[k])
    axes[0].plot([0,1],[0,1],ls=':',color='gray');axes[0].set(xlabel='Taux de faux positifs',ylabel='Sensibilité CR1',title='Discrimination de la rémission');axes[0].legend(fontsize=9)
    calibration=pd.read_csv(OUT/'calibration_validation.csv')
    for k in KINDS:
        cc=calibration[(calibration.task=='remission')&(calibration.model==k)]
        axes[1].plot(cc.predicted,cc.observed,'o-',label=LABEL[k],color=COLORS[k])
    axes[1].plot([0,1],[0,1],ls=':',color='gray');axes[1].set(xlabel='Probabilité prédite de CR1',ylabel='Proportion observée de CR1',title='Calibration descriptive par tertiles',xlim=(0,1),ylim=(0,1));axes[1].legend(fontsize=9)
    fig.suptitle('Rémission publiée CR1 — validation sur 75 patients');fig.tight_layout();fig.savefig(figdir/'remission_validation.png');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10,4.5))
    for ax,t in zip(axes,[12,24]):
        for k in KINDS:
            cc=calibration[(calibration.task=='survival')&(calibration.model==k)&(calibration.horizon==t)]
            ax.plot(cc.predicted,cc.observed,'o-',color=COLORS[k],label=LABEL[k])
        ax.plot([0,1],[0,1],ls=':',color='gray');ax.set(xlim=(0,1),ylim=(0,1),xlabel='Survie prédite moyenne',ylabel='Survie observée Kaplan-Meier',title=f'Survie à {t} mois');ax.legend(fontsize=9)
    fig.suptitle('Calibration externe descriptive — tertiles de 25 patients');fig.tight_layout();fig.savefig(figdir/'calibration_survie.png');plt.close(fig)
    def pretty(df,cols):return df.reset_index()[['model',*cols]].rename(columns={'model':'Modèle'}).replace({'Modèle':LABEL})
    warning_count=0
    for f in OUT.glob('tuning_*.json'):warning_count+=len(json.loads(f.read_text(encoding='utf8'))['warnings'])
    coef=pd.read_csv(OUT/'coefficients_finaux.csv')
    combined_proteins=coef[(coef.task=='survival')&(coef.model=='combined')&(~coef.feature.isin(CONFIG['clinical']))]
    n_combined=int(combined_proteins.coefficient.abs().gt(1e-8).sum())
    n_bootstrap_failures=len(json.loads((OUT/'bootstrap_echecs.json').read_text(encoding='utf8')))
    text=f'''# Protéome imputé, sexe, survie et rémission : résultats allemands

## Population et protocole

- Développement : 177 patients, 67 décès, 125 CR1 et 52 no CR1. Aucun patient retiré ; notamment F11, F86 et F132 sont conservés.
- 3 823 gènes communs avec annotations uniques et accession canonique commune, sélectionnés sans les issues de validation. Les groupes protéiques ne sont pas nécessairement identiques malgré cet appariement.
- Source : nouveau classeur, feuille Proteome impute log2. Les z-scores descriptifs globaux ne sont pas utilisés pour la validation croisée.
- Référence clinique : âge + sexe + ELN. Les données obtenues après traitement ne sont pas des prédicteurs.
- Validation interne imbriquée : 5 partitions externes et 3 internes, une répétition. Filtrage des constantes et scaling estimés sur chaque apprentissage. Les sept candidats historiques ne servent pas de présélection.
- Modèles de survie : Cox clinique avec faible ridge fixe ; Cox Elastic Net protéomique et combiné. Modèles de rémission : logistiques L2, seuil 0,5. Les pénalités logistiques touchent aussi la clinique dans le combiné.
- Rémission : statut CR1 publié, défini à 45 jours après le dernier cycle d'induction, pouvant inclure des cytopénies résiduelles. Ce n'est pas la probabilité de rémission à un horizon fixe depuis le diagnostic.

## Validation interne — moyennes des cinq partitions

### Survie

{table(pretty(sim,sicols))}

### Rémission

{table(pretty(rim,ricols))}

Les partitions partagent des patients d'apprentissage : leurs moyennes sont descriptives et leur dispersion n'est pas un intervalle de confiance. Les scores entre survie et rémission ne mesurent pas la même tâche.

## Harmonisation et verrouillage

Une seule règle a été définie avant les scores externes : z-score par protéine dans chaque cohorte. Les 75 protéomes cibles fournissent leurs moyennes et écarts-types sans leurs issues. Les variables cliniques gardent les paramètres de découverte. Aucune transformation concurrente ni recalibration externe n'est évaluée.

Il s'agit d'une adaptation transductive à une cohorte, pas d'une validation sur un patient isolé. Elle retire aussi les différences biologiques moyennes et ne résout pas toute l'hétérogénéité LFQ/SILAC. La survie de base est transférée depuis la découverte.

- Modèles verrouillés : {lock['locked_utc']}.
- Prédictions externes figées avant chargement des issues : {receipt['predictions_frozen_utc']}.
- Modèle SHA-256 : `{lock['model_sha256']}`.
- Les descriptions et résultats publiés des cohortes étaient déjà connus ; aucune revendication d'étude prospective.

## Validation sur les 75 patients

{receipt['deaths']} décès ; {receipt['CR1']} CR1 et {75-receipt['CR1']} no CR1. Une valeur ELN manquante est remplacée par le mode de découverte ({receipt['ELN_fill_from_discovery']}). La version ELN cible reste à confirmer documentairement. Le patient de 17 ans est conservé comme dans le fichier source.

À 12 mois : {receipt['n_at_risk_12']} patients à risque, {receipt['n_censored_before_12']} censurés avant l'horizon. À 24 mois : {receipt['n_at_risk_24']} à risque, {receipt['n_censored_before_24']} censurés avant l'horizon. La censure est traitée par les méthodes de survie, sans fabriquer des labels vivants/morts pour les censures précoces.

### Survie

{table(se[['model',*sicols]].rename(columns={'model':'Modèle'}).replace({'Modèle':LABEL}))}

### Rémission

{table(re[['model','auc','brier','balanced_accuracy','sensitivity_CR1','specificity_no_CR1']].rename(columns={'model':'Modèle'}).replace({'Modèle':LABEL}))}

### Différences combiné moins clinique : intervalles bootstrap à 95 %

{table(uncertain[uncertain.comparison.eq('combined_minus_clinical')][['task','metric','low','high','n_bootstrap']])}

Pour le C-index et l'AUC, une différence positive favorise le combiné. Pour Brier, une différence négative favorise le combiné. Sur 500 tirages appariés, {500-n_bootstrap_failures} sont exploitables : {n_bootstrap_failures} tirages sans les deux classes de rémission ont été exclus des comparaisons appariées. Ces intervalles sont conditionnels aux modèles et au scaling cible fixés. Ils n'intègrent pas l'incertitude de l'apprentissage ou du scaling. Les tertiles de calibration, avec 25 patients chacun, restent exploratoires.

## Interprétation

- En validation interne, la référence clinique fait mieux en moyenne que les modèles protéomique et combiné, aussi bien pour la survie que pour la rémission avec les procédures testées.
- Le Cox combiné final retient **{n_combined} protéine** : la pénalisation choisie sur la découverte ramène le modèle à ses covariables cliniques. Son C-index externe est identique à celui de la référence clinique. Les écarts de Brier de l'ordre de 0,0001 proviennent des ajustements numériques/régularisations différents, et ne constituent pas un bénéfice des protéines.
- Le modèle protéomique seul a un Brier externe inférieur à la référence clinique, mais un classement des risques faible (C-index autour de 0,56). Cela n'établit pas une amélioration reproductible ; aucune nouvelle méthode n'a été choisie à partir de ce résultat.
- La validation CR1 ne contient que cinq non-rémissions. Au seuil prédéfini de 0,5, tous les modèles prédisent CR1 pour les 75 patients : sensibilité CR1 100 %, spécificité pour no CR1 0 %, exactitude équilibrée 50 %. L'exactitude brute de 93,3 % serait trompeuse.
- L'AUC du combiné pour CR1 est supérieure à celle du clinique en valeur ponctuelle, mais l'intervalle de leur différence inclut zéro et son Brier est moins bon. L'ajout des protéines n'a pas de bénéfice prédictif établi dans cette expérience.

La calibration externe, surtout à 24 mois pour la survie, est imparfaite. Ces modèles restent des expériences de recherche, sans validation d'une utilisation clinique individuelle.

## Limites et contrôles

- Imputation publiée sur l'ensemble des cohortes : cette étape ne peut pas être réestimée dans chaque partition.
- Cohorte de validation petite, plus ancienne et de composition ELN différente ; précision limitée, en particulier pour les non-rémissions.
- Absence de comparaison des transformations après observation des scores externes. Une amélioration n'est pas supposée acquise.
- Les métriques IPCW utilisent la censure estimée dans l'apprentissage, dont le transport à la validation est une hypothèse ; Harrell est aussi fourni à titre descriptif.
- {warning_count} messages numériques ou d'échec enregistrés dans les grilles internes. Les réglages invalides sont exclus des choix ; les détails ne sont pas masqués.
- Vérification : empreintes et chronologie des verrous, absence de recouvrement des partitions, 708 prédictions internes et 300 externes par tâche, présence du sexe, bornes et monotonie des probabilités. Brier de rémission et concordance de Harrell revérifiés indépendamment.
- Reprise technique : un nom d'index perdu a interrompu l'export de la clinique après sauvegarde des prédictions et scores. La restitution a été reprise depuis ces prédictions immuables. Les scores antérieurs ont été revérifiés à 1e-12. Aucun modèle, paramètre, seuil ou scaling n'a été modifié.

Les sorties de l'ancien protocole restent inchangées. Les chiffres de cette étape ne doivent pas être comparés comme un effet isolé du sexe : population, imputation, ensemble de protéines et partitions ont aussi changé.
'''
    (OUT/'SYNTHESE.md').write_text(text,encoding='utf8')
    print(se.to_string(index=False));print(re.to_string(index=False));print('Report and verification saved')

if __name__=='__main__':main()
