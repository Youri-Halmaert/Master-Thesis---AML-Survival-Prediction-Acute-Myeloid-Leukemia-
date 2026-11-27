"""Audit saved nested folds, report calibration and conditional paired uncertainty."""
from pathlib import Path
import sys,json,hashlib,importlib.metadata
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import run_china_validation as run
core=run.core
import pandas as pd
import numpy as np
import joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.utils import concordance_index
from threadpoolctl import threadpool_limits
OUT=run.OUT
LABELS={'clinical':'Clinique','proteomic':'Protéines','combined':'Combiné','null':'Kaplan–Meier (référence)'}
METRICS=['uno_cindex_36','harrell_cindex','brier_12','brier_24']

def audit(raw,p,ep):
    out=OUT/ep;c=run.clinical(raw,ep);results=[];seen=[]
    protocol=json.loads((OUT/'protocol.json').read_text(encoding='utf8'))
    assert protocol['code_sha256']==core.digest(ROOT/'scripts/run_china_validation.py')
    assert protocol['core_sha256']==core.digest(ROOT/'src/aml_imputed_validation.py')
    for file,sha in protocol['inputs'].items():assert core.digest(ROOT/file)==sha
    for fold in range(1,6):
        r=joblib.load(out/f'fold_{fold}.joblib');a=r['train_ids'];b=r['test_ids'];seen.extend(b)
        assert not set(a)&set(b) and set(a)|set(b)==set(c.index)
        assert r['protocol_hash']==core.digest(OUT/'protocol.json')
        assert r['bundle']['pre'].training_ids==a
        np.testing.assert_allclose(r['bundle']['pre'].ps.mean_,p.loc[a,r['bundle']['pre'].genes].mean(),atol=1e-12)
        inner_seen=[]
        for split in r['tuning']['splits']:
            ia=set(split['train_ids']);ib=set(split['test_ids']);inner_seen+=split['test_ids']
            assert not ia&ib and ia|ib==set(a) and not (ia|ib)&set(b)
        assert sorted(inner_seen)==sorted(a)
        sp=run.predict(r['bundle'],p.loc[b],c.loc[b])
        np.testing.assert_allclose(sp.select_dtypes('number'),r['predictions'].select_dtypes('number'),atol=1e-12)
        assert sp[['ID','model']].equals(r['predictions'][['ID','model']])
        for k in core.KINDS+['null']:
            pred=sp[sp.model.eq(k)].set_index('ID').loc[b]
            calc=core.survival_metrics(r['bundle']['y_train'],c.loc[b],pred)
            old=next(m for m in r['metrics'] if m['model']==k)
            np.testing.assert_allclose([calc[m] for m in METRICS],[old[m] for m in METRICS],atol=1e-12)
            independent=concordance_index(c.loc[b,'OS [months]'],-pred.risk,c.loc[b,'Death Event'])
            assert abs(independent-calc['harrell_cindex'])<1e-12
        results.append(r)
    assert sorted(seen)==sorted(c.index) and len(seen)==len(set(seen))
    lock=json.loads((out/'model_lock.json').read_text(encoding='utf8'))
    assert lock['protocol_sha256']==core.digest(OUT/'protocol.json') and lock['model_sha256']==core.digest(out/'final_models.joblib')
    final=joblib.load(out/'final_models.joblib')
    assert final['pre'].training_ids==list(c.index)
    assert final['choices']==lock['choices']
    # Check executable probabilities without reporting optimistic training performance.
    run.predict(final,p,c)
    return c,results

def bootstrap(c,results,out):
    path=out/'bootstrap_conditionnel.csv'
    if path.exists():return pd.read_csv(path,keep_default_na=False)
    rng=np.random.default_rng(run.CONFIG['seed']+200);rows=[];failures=[]
    for repeat in range(500):
        accum={k:{m:[] for m in METRICS} for k in core.KINDS+['null']}
        try:
            for r in results:
                ids=r['test_ids'];positions=rng.integers(0,len(ids),len(ids));cb=c.loc[ids].iloc[positions]
                for k in accum:
                    pred=r['predictions'].query('model == @k').set_index('ID').loc[ids].iloc[positions]
                    scores=core.survival_metrics(r['bundle']['y_train'],cb,pred)
                    for m in METRICS:accum[k][m].append(scores[m])
            for k in accum:
                rows.append({'replicate':repeat,'model':k,**{m:float(np.mean(accum[k][m])) for m in METRICS}})
        except (ValueError,ZeroDivisionError) as e:failures.append({'replicate':repeat,'error':str(e)})
        if repeat%100==0:print(out.name,'bootstrap',repeat,flush=True)
    core.csv(path,rows);core.jsave(out/'bootstrap_echecs.json',failures)
    return pd.DataFrame(rows)

def report_endpoint(raw,p,ep):
    out=OUT/ep;c,results=audit(raw,p,ep);boot=bootstrap(c,results,out)
    fm=pd.read_csv(out/'metriques_partitions.csv',keep_default_na=False)
    summary=[]
    for k in core.KINDS+['null']:
        for m in METRICS:
            v=fm.loc[fm.model.eq(k),m];b=boot.loc[boot.model.eq(k),m]
            summary.append({'model':k,'metric':m,'mean':v.mean(),'fold_sd':v.std(),'conditional_lower_95':b.quantile(.025),'conditional_upper_95':b.quantile(.975)})
    core.csv(out/'resume.csv',summary)
    comparisons=[]
    for k in ['proteomic','combined']:
        for m in METRICS:
            b=boot.pivot(index='replicate',columns='model',values=m);delta=b[k]-b['clinical']
            f=fm.pivot(index='fold',columns='model',values=m)
            comparisons.append({'comparison':k+' - clinical','metric':m,'mean_difference':(f[k]-f['clinical']).mean(),
                                'conditional_lower_95':delta.quantile(.025),'conditional_upper_95':delta.quantile(.975)})
    core.csv(out/'comparaisons_appariees.csv',comparisons)
    pred=pd.read_csv(out/'predictions_oof.csv',keep_default_na=False)
    calibration=[]
    for k in core.KINDS:
        sp=pred[pred.model.eq(k)].set_index('ID').loc[c.index]
        for t in [12,24]:
            groups=pd.qcut(sp[f'survival_{t}'],q=3,labels=False,duplicates='drop')
            for group in sorted(groups.dropna().unique()):
                ids=groups.index[groups.eq(group)];cc=c.loc[ids]
                km=KaplanMeierFitter().fit(cc['OS [months]'],cc['Death Event'])
                ci=km.confidence_interval_.loc[km.confidence_interval_.index<=t].iloc[-1]
                calibration.append({'model':k,'month':t,'group':int(group)+1,'n':len(cc),'at_risk':int(cc['OS [months]'].ge(t).sum()),
                                    'predicted':sp.loc[ids,f'survival_{t}'].mean(),'observed_KM':float(km.predict(t)),
                                    'km_lower_95':ci.iloc[0],'km_upper_95':ci.iloc[1]})
    cal=pd.DataFrame(calibration);core.csv(out/'calibration_oof.csv',cal)
    coef=pd.read_csv(out/'coefficients_partitions.csv');sel=coef[coef.coefficient.abs().gt(1e-8)&~coef.feature.isin(core.CONFIG['clinical'])]
    stability=sel.groupby(['model','feature']).agg(selected_folds=('fold','nunique'),mean_coefficient_when_selected=('coefficient','mean')).reset_index()
    stability=stability.sort_values(['model','selected_folds','feature'],ascending=[True,False,True])
    ann=pd.read_csv(OUT/'annotation_proteines.csv').rename(columns={'PG.ProteinGroups':'feature'})
    core.csv(out/'stabilite_proteines.csv',stability.merge(ann,on='feature',how='left'))
    final_coef=pd.read_csv(out/'coefficients_finaux.csv')
    core.csv(out/'coefficients_finaux_annotes.csv',final_coef.merge(ann,on='feature',how='left'))
    counts=[]
    for i,r in enumerate(results,1):
        for k in ['proteomic','combined']:
            counts.append({'fold':i,'model':k,'selected_proteins':int(((sel.fold==i)&(sel.model==k)).sum()),'fraction':r['bundle']['choices'][k]})
    core.csv(out/'nombre_proteines.csv',counts)
    numerical=[];admissible=[]
    for i,r in enumerate(results,1):
        for warning in r['tuning']['warnings']:
            numerical.append({'stage':f'outer_{i}_tuning',**warning})
        for warning in r['bundle']['warnings']:
            numerical.append({'stage':f'outer_{i}_fit',**warning})
        for k,rows in r['tuning']['scores'].items():
            scores=pd.DataFrame(rows)
            for fraction in core.CONFIG['cox_fractions']:
                n=int(scores.loc[scores.fraction.eq(fraction),'fold'].nunique())
                admissible.append({'fold':i,'model':k,'fraction':fraction,'valid_inner_folds':n,'eligible':n==3,
                                   'selected':fraction==r['bundle']['choices'][k]})
    final_tuning=json.loads((out/'tuning_final.json').read_text(encoding='utf8'))
    numerical += [{'stage':'final_tuning',**w} for w in final_tuning['warnings']]
    numerical += [{'stage':'final_fit',**w} for w in joblib.load(out/'final_models.joblib')['warnings']]
    core.jsave(out/'avertissements_numeriques.json',numerical)
    core.csv(out/'candidats_admissibles.csv',admissible)
    support=[]
    for i,r in enumerate(results,1):
        ya=r['bundle']['y_train'];km=KaplanMeierFitter().fit(ya['time'],~ya['event'])
        for t in [12,24,36]:support.append({'fold':i,'month':t,'train_censoring_survival':float(km.predict(t)),
                                          'train_at_risk':int((ya['time']>=t).sum()),'test_at_risk':int(c.loc[r['test_ids'],'OS [months]'].ge(t).sum())})
    core.csv(out/'support_suivi.csv',support)
    fig,axs=plt.subplots(1,3,figsize=(12,4))
    for ax,m,title in zip(axs,['uno_cindex_36','brier_12','brier_24'],['C-index Uno à 36 mois ↑','Brier à 12 mois ↓','Brier à 24 mois ↓']):
        for i,k in enumerate(core.KINDS+['null']):
            s=next(x for x in summary if x['model']==k and x['metric']==m)
            ax.plot([i,i],[s['conditional_lower_95'],s['conditional_upper_95']],color='steelblue')
            ax.scatter(i,s['mean'],color='navy',zorder=3)
            ax.scatter(np.full(5,i)+np.linspace(-.1,.1,5),fm.loc[fm.model.eq(k),m],color='gray',s=12,alpha=.6)
        ax.set_xticks(range(4),[LABELS[k] for k in core.KINDS+['null']],rotation=35,ha='right',fontsize=8)
        ax.set_title(title,fontsize=11);ax.grid(axis='y',alpha=.2)
    fig.suptitle(f'Chine — {ep} : validation interne imbriquée, 374 patients\nBarres : IC conditionnels ; points gris : partitions',fontsize=12)
    fig.tight_layout();fig.savefig(out/'performance.png',dpi=160);plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(9,4))
    for ax,t in zip(axs,[12,24]):
        ax.plot([0,1],[0,1],'--',color='gray')
        for k in core.KINDS:
            v=cal[cal.model.eq(k)&cal.month.eq(t)]
            ax.errorbar(v.predicted,v.observed_KM,yerr=[v.observed_KM-v.km_lower_95,v.km_upper_95-v.observed_KM],marker='o',label=LABELS[k],capsize=3)
        ax.set(xlim=(0,1),ylim=(0,1),xlabel='Probabilité prédite',ylabel='Survie observée (Kaplan–Meier)',title=f'{ep} à {t} mois')
        ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.suptitle('Calibration descriptive des prédictions hors entraînement');fig.tight_layout();fig.savefig(out/'calibration.png',dpi=160);plt.close(fig)
    core.jsave(out/'verification.json',{'passed':True,'patients':len(c),'events':int(c['Death Event'].sum()),'unique_oof_per_model':True,
                                      'no_overlap_outer_inner':True,'scaling_training_only':True,'predictions_reproduced':True,
                                      'harrell_independently_verified':True,'input_code_model_hashes_verified':True,
                                      'final_prediction_smoke_check':True,'bootstrap_success':int(boot.replicate.nunique())})
    print(ep,'report verified',flush=True)
    return pd.DataFrame(summary),pd.DataFrame(comparisons)

def main():
    raw=pd.read_csv(OUT/'clinique_source.csv').set_index('ID')
    assert raw.EFS.le(raw.OS).all()
    assert raw.loc[raw.OS_status.eq(1),'EFS_status'].eq(1).all()
    source=ROOT/'données chinoises/Protein_abundance_of_374_AML_patients_after_adjusting_batch_effects.csv'
    published_md5='96ff1ed0394b29329f6a5781b6e810bf'
    assert hashlib.md5(source.read_bytes()).hexdigest()==published_md5
    core.jsave(OUT/'provenance.json',{'source':'https://zenodo.org/records/14160480','published_md5':published_md5,
                                   'local_matches_published_file':True,'accessed_date':'2026-11-02'})
    core.jsave(OUT/'environnement.json',{'python':sys.version,
                                       'packages':{name:importlib.metadata.version(name) for name in
                                                   ['numpy','pandas','scikit-learn','scikit-survival','lifelines','joblib','matplotlib']},
                                       'report_code_sha256':core.digest(__file__)})
    p=pd.read_csv(source).set_index('PG.ProteinGroups')[raw.index].T.astype(float);p.index.name='ID'
    summaries={};comparisons={}
    with threadpool_limits(limits=2):
        for ep in ['OS','EFS']:summaries[ep],comparisons[ep]=report_endpoint(raw,p,ep)
    descriptive=[]
    fig,axs=plt.subplots(1,2,figsize=(10,4))
    for ep,ax in zip(['OS','EFS'],axs):
        duration=raw[ep]/30.4375;event=raw[ep+'_status']
        km=KaplanMeierFitter().fit(duration,event,label=ep)
        km.plot_survival_function(ax=ax,ci_show=True)
        reverse=KaplanMeierFitter().fit(duration,1-event)
        for t in [12,24,36]:
            descriptive.append({'endpoint':ep,'month':t,'n':len(raw),'events_total':int(event.sum()),
                                'n_at_risk':int(duration.ge(t).sum()),'KM_survival':float(km.predict(t)),
                                'reverse_KM_followup_months':float(reverse.median_survival_time_)})
        ax.set(xlim=(0,60),ylim=(0,1),xlabel='Temps (mois)',ylabel='Probabilité de survie',title=f'{ep} — cohorte complète')
        ax.grid(alpha=.2)
    fig.tight_layout();fig.savefig(OUT/'survie_descriptive.png',dpi=160);plt.close(fig)
    core.csv(OUT/'suivi_descriptif.csv',descriptive)
    text=['# Analyse chinoise — survie globale et survie sans événement','',
          'Analyse indépendante de l’Allemagne : 374 patients, 10 016 groupes protéiques, 131 événements OS et 171 événements EFS. Les durées sont en jours (validation du tuteur), converties en mois par division par 30,4375. Statuts interprétés selon le codage conventionnel 1=événement, 0=censure. Le fichier ne fournit pas de dictionnaire détaillé des événements EFS ; cette analyse secondaire conserve cette limite.', '',
          '## Résultats de validation interne imbriquée', '',
          'Cinq partitions externes de validation croisée, trois partitions internes pour régler la pénalisation. Âge, sexe et ELN 2017 dans la référence clinique. Cox clinique à faible pénalisation ridge ; Cox elastic net pour les protéines et le modèle combiné, avec covariables cliniques non pénalisées dans ce dernier. Sélection parcimonieuse selon le C-index Uno à 36 mois. Les 374 patients ont chacun une prédiction hors entraînement par modèle. Aucun jeu de validation externe chinois n’est disponible.', '',
          '| Critère (moyenne des 5 partitions) | Clinique | Protéines | Combiné | Référence KM |','|---|---:|---:|---:|---:|']
    for ep,summary in summaries.items():
        for m,label in [('uno_cindex_36','C-index Uno'),('brier_12','Brier 1 an'),('brier_24','Brier 2 ans')]:
            vals=[summary.loc[summary.model.eq(k)&summary.metric.eq(m),'mean'].iloc[0] for k in core.KINDS+['null']]
            text.append('| '+ep+' — '+label+' | '+' | '.join(f'{v:.3f}' for v in vals)+' |')
    text+=['','Un C-index plus élevé est préférable ; un score de Brier plus faible est préférable. Le modèle KM n’utilise aucune caractéristique individuelle. Les scores OS et EFS répondent à des questions différentes.','', '## Apport des protéines et incertitude','']
    for ep,comp in comparisons.items():
        r=comp[comp.comparison.eq('combined - clinical')&comp.metric.eq('uno_cindex_36')].iloc[0]
        text.append(f"- {ep} : différence combiné − clinique = {r.mean_difference:+.3f}, intervalle conditionnel à 95 % [{r.conditional_lower_95:+.3f} ; {r.conditional_upper_95:+.3f}].")
    text+=['','Les intervalles proviennent de 500 rééchantillonnages appariés au sein des partitions, sur des modèles et prédictions figés. Ils ne représentent pas toute l’incertitude du réentraînement, de la sélection ou du prétraitement initial. Les partitions partagent des patients d’entraînement. Ces intervalles ne suffisent donc pas à établir une supériorité clinique ; une validation indépendante reste nécessaire.', '',
           '## Harmonisation et limites','',
           '- Valeurs fournies conservées sans nouveau logarithme. Standardisation z-score apprise uniquement dans chaque partition d’entraînement ; mêmes paramètres appliqués aux patients testés. Le fichier source contient déjà une correction des lots, effectuée sur la cohorte entière : la validation ne réévalue pas cette étape et peut rester optimiste pour un nouvel établissement.',
           '- La matrice est complète, mais des valeurs exactement répétées sont fréquentes. Leurs fréquences sont exportées ; elles ne sont pas recodées arbitrairement en valeurs manquantes. Le détail du logarithme et de l’imputation initiaux n’a pas été confirmé dans les fichiers disponibles.',
           '- Certains chemins à faible pénalisation peuvent rencontrer des erreurs numériques. La récupération prévue teste des préfixes plus courts ; seules les pénalités évaluables dans les trois partitions internes sont admissibles. Les échecs et les candidats admissibles sont exportés, sans remplacer une performance manquante par zéro.',
           '- Budget numérique de 10 000 itérations, tolérance 1e-6, avec rejet des estimations non convergées. Une tentative initiale à 200 000 itérations est archivée, incomplète. Le budget a été révisé pour la faisabilité numérique, sans sélection sur les scores de validation ; toutes les partitions ont été recalculées. Le protocole allemand utilisait 200 000 itérations.',
           '- Population conservée intégralement : 70 cas PML::RARA, des mineurs et plusieurs groupes de traitement. Les tableaux décrivent aussi les 234 adultes non-APL du groupe SOC ; aucun sous-groupe n’est choisi en fonction de son score. Ces différences de population empêchent une comparaison directe des scores avec l’Allemagne.',
           '- Ni HSCT, ni traitement reçu, ni sous-type protéomique calculé sur la cohorte entière ne sont utilisés comme prédicteurs de référence. La greffe est une information postérieure potentielle.',
           '- CR1 absente : aucun modèle de rémission ni aucune AUC CR1 chinoise ne sont calculés. L’EFS ne permet pas de reconstruire la rémission.',
           '- Pas de validation externe chinoise. Les 75 Allemands, déjà évalués, ne deviennent pas un jeu indépendant pour choisir après coup une transformation chinoise. Aucun modèle allemand existant n’est modifié.', '',
           '## Livrables et reproduction','',
           '`05_chine_survie.ipynb` présente les résultats exécutés. `OS/` et `EFS/` contiennent prédictions hors entraînement, scores par partition, calibration, intervalles conditionnels, stabilité des protéines, modèles finaux et contrôles. Les modèles finaux sont entraînés sur tous les patients ; leurs performances annoncées viennent uniquement de la validation croisée.', '',
           'Calcul : `.venv/Scripts/python.exe scripts/run_china_validation.py`. Rapport : `.venv/Scripts/python.exe scripts/report_china_validation.py`. Notebook : `.venv/Scripts/python.exe scripts/execute_notebook.py --source 05_chine_survie.py`.', '',
           'Source publique de la matrice : [Zenodo, Proteomic and phosphoproteomic profiling of AML](https://zenodo.org/records/14160480). Le dépôt décrit une matrice de 374 patients corrigée des lots. Son empreinte MD5 publiée correspond exactement au fichier local (contrôle dans `provenance.json`). Article associé : DOI 10.1182/blood.2024027692.']
    (OUT/'SYNTHESE.md').write_text('\n'.join(text)+'\n',encoding='utf8')

if __name__=='__main__':main()
