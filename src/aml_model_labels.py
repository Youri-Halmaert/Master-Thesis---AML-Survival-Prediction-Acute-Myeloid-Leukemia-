"""Presentation labels shared by the German and Chinese model comparisons."""
LABELS={
    'null':('Référence sans prédicteur','Référence'),
    'clinical':('Clinique','Clinique'),
    'previous_clinical':('Clinique · protocole précédent','Clinique'),
    'inner_selected':('Sélection du modèle en validation interne','Sélection interne'),
}
for family,label in [('linear','linéaire'),('pca','PCA + linéaire'),('forest','random forest')]:
    LABELS[f'{family}_proteomic']=(f'Protéome seul · {label}','Protéome')
    LABELS[f'{family}_combined']=(f'Clinique + protéome · {label}','Clinique + protéome')
    for panel,name in [('mito_panel_5','Mito (5)'),('therapeutic_targets_2','BCL2/CD47')]:
        LABELS[f'target_{panel}_{family}']=(f'Clinique + {name} · {label}','Target proteins')
for prefix,name,category in [('clinical','Clinique','Clinique'),('mito','Clinique + Mito (5)','Target proteins'),('therapeutic','Clinique + BCL2/CD47','Target proteins'),('pathways','Clinique + voies biologiques','Voies biologiques'),('pca','Clinique + PCA du protéome','Clinique + protéome')]:
    for family,label in [('linear','linéaire'),('forest','random forest')]:
        LABELS[f'{prefix}_{family}']=(f'{name} · {label}',category)
