from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=Path(__file__).resolve().parent
data=pd.read_csv(out/'calibration.csv')
whole=data[data.variable.eq('ensemble')]
def comparison(frame,indices):
    p=frame.pivot(index=indices,columns='base',values='predite')
    obs=frame[frame.base.eq('commun')].set_index(indices)
    p['obs']=obs.observee
    p['n']=obs.n
    p['suivis']=obs.a_risque
    return p.reset_index()
def rows(frame,indices):
    values=comparison(frame,indices)
    lines=['| '+' | '.join(indices+['n','À risque','KM (%)','Base commune (%)','Base par étude (%)'])+' |',
           '|'+'---|'*(len(indices)+5)]
    for _,r in values.iterrows():
        cells=[str(r[k]) for k in indices]+[str(int(r.n)),str(int(r.suivis))]+[f'{100*r[k]:.1f}'.replace('.',',') for k in ['obs','commun','par_etude']]
        lines.append('| '+' | '.join(cells)+' |')
    return '\n'.join(lines)
priority=['BeatAML','CPTAC']
fig,axes=plt.subplots(1,2,figsize=(10,5),sharex=True,sharey=True)
for ax,cohort in zip(axes,priority):
    section=data[(data.variable=='tiers_survie_predite')&(data.cohorte==cohort)&(data.cible=='principal')&(data.mois==24)]
    ax.plot([0,1],[0,1],color='0.6',linestyle='--')
    for mode,label,color in [('commun','Base commune','#aa4c2e'),('par_etude','Base par étude','#136f84')]:
        sub=section[section.base==mode].sort_values('predite')
        ax.errorbar(sub.predite,sub.observee,yerr=np.vstack([sub.observee-sub.IC95_obs_bas,sub.IC95_obs_haut-sub.observee]),fmt='o-',capsize=3,color=color,label=label)
    ax.set_title(cohort)
    ax.set(xlim=(0,1),ylim=(0,1),xlabel='Survie prédite à 24 mois')
    ax.legend(loc='upper left',fontsize=8)
axes[0].set_ylabel('Survie observée (Kaplan–Meier)')
fig.tight_layout()
fig.savefig(out/'calibration_24_mois.png',dpi=160)
eln=data[(data.variable=='eln')&(data.mois==24)&data.cohorte.isin(priority)&(data.cible=='principal')&data.groupe.isin(['Favorable','Intermediate','Adverse'])]
summary=['# Calibration du modèle regroupé à 12 et 24 mois',
'Chaque probabilité provient du modèle entraîné sur les quatre autres plis. La comparaison porte sur le Cox clinique + cinq composantes protéomiques de l’étape 14, avec pénalité fixée à 10. Chaque patient a une prédiction par modèle et définition de suivi. Les probabilités ont permis de reproduire les quatre métriques archivées dans chacun des 80 cas (pli, étude, durée, risque de base).',
'## Survie observée et prédite',
'Les pourcentages prédits sont les moyennes des probabilités individuelles. La survie observée est estimée par Kaplan–Meier en tenant compte de la censure. La colonne « À risque » compte les patients encore suivis juste avant l’horizon. Une prédiction supérieure à KM correspond à une surestimation de la survie moyenne.',
rows(whole[whole.cible.eq('principal')],['cohorte','mois']),
'## Sensibilité à la durée CPTAC',
rows(whole[whole.cohorte.eq('CPTAC')],['cible','mois']),
'Les mêmes patients et partitions sont employés. L’alternative modifie les durées des patients décédés de CPTAC pendant l’entraînement et l’évaluation. Le point de départ des durées reste à confirmer.',
'## Groupes ELN à 24 mois',
rows(eln,['cohorte','groupe']),
'Les résultats par sexe, âge et ELN (y compris les libellés manquants ou ambigus) sont dans calibration.csv. Une ligne est signalée comme fragile avec moins de 20 patients ou moins de 10 encore suivis à l’horizon. Une estimation sans suivi suffisant à l’horizon reste vide sauf si la survie estimée est déjà tombée à zéro.',
'## Calibration selon la probabilité prédite',
'![Calibration par tiers de survie prédite](calibration_24_mois.png)',
'Chaque point regroupe un tiers de la cohorte, défini à partir des prédictions hors entraînement du modèle concerné. Les patients peuvent changer de tiers selon le modèle. Les barres représentent les intervalles de confiance de Kaplan–Meier, conditionnels aux groupes. Elles ne quantifient pas l’incertitude du réentraînement. Un point sous la diagonale correspond à une survie surestimée. Un accord global peut masquer des écarts entre groupes.',
'Les deux modèles ont des coefficients réestimés. La comparaison décrit les patients de cohortes représentées dans l’entraînement. Les estimations KM supposent une censure indépendante au sein du groupe analysé. Aucun ajustement supplémentaire des prédictions de test n’a été effectué.']
summary.insert(1,'Avec la durée principale à 24 mois, le modèle à base commune surestime la survie dans BeatAML et CPTAC. Le modèle stratifié réduit l’écart moyen dans les deux cohortes. Dans CPTAC, la surestimation passe d’environ 18 à 3 points de pourcentage. Dans BeatAML, la survie prédite passe de 51,4 % à 41,1 %, pour une estimation observée de 43,8 %.')
summary.insert(summary.index('## Calibration selon la probabilité prédite'),'Dans CPTAC, le modèle stratifié surestime encore la survie à 24 mois du groupe favorable (46,7 % prédits contre 29,1 % observés) et sous-estime celle du groupe adverse (26,5 % contre 37,5 %). Dans BeatAML, pour le groupe favorable, il prédit 58,4 % contre 69,6 % observés. Le groupe intermédiaire de BeatAML ne compte plus qu’un patient à risque à 24 mois. La précision des comparaisons de sous-groupes est donc très inégale.')
(out/'SYNTHESE.md').write_text('\n\n'.join(summary),encoding='utf-8')
