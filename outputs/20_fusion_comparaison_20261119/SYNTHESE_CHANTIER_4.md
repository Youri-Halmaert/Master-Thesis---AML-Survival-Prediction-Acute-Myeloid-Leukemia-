# Chantier 4 — regroupement et découpages temporels

912 patients et 3 597 protéines communes. Comparaison appariée de 11 variantes, 5 plis externes × 3 internes.

## Horizon 6 mois — moyenne macro

| Modèle | Brier séparé | Brier regroupé | Δ Brier | AUC séparée | AUC regroupée | Δ AUC |
|---|---:|---:|---:|---:|---:|---:|
| Clinique · Cox ridge | 0.150 | 0.157 | 0.007 | 0.694 | 0.700 | 0.006 |
| Clinique · forêt de survie | 0.150 | 0.158 | 0.008 | 0.690 | 0.713 | 0.023 |
| Clinique + PCA · Cox ridge | 0.148 | 0.154 | 0.007 | 0.710 | 0.715 | 0.005 |
| PCA seule · Cox ridge | 0.161 | 0.172 | 0.011 | 0.602 | 0.568 | -0.034 |
| Clinique + BCL2/CD47 · Cox ridge | 0.151 | 0.156 | 0.005 | 0.697 | 0.706 | 0.009 |
| Clinique + BCL2/CD47 · forêt | 0.149 | 0.158 | 0.009 | 0.699 | 0.707 | 0.007 |
| Clinique + voies biologiques · Cox ridge | 0.145 | 0.154 | 0.010 | 0.718 | 0.711 | -0.007 |
| Clinique + voies biologiques · forêt | 0.146 | 0.153 | 0.007 | 0.724 | 0.723 | -0.001 |
| Clinique + protéome · Cox Elastic Net | 0.159 | 0.154 | -0.005 | 0.681 | 0.715 | 0.034 |
| Protéome seul · Cox Elastic Net | 0.176 | 0.165 | -0.012 | 0.605 | 0.647 | 0.042 |
| Protéome seul · forêt de survie | 0.161 | 0.161 | 0.001 | 0.636 | 0.640 | 0.004 |

## Horizon 12 mois — moyenne macro

| Modèle | Brier séparé | Brier regroupé | Δ Brier | AUC séparée | AUC regroupée | Δ AUC |
|---|---:|---:|---:|---:|---:|---:|
| Clinique · Cox ridge | 0.191 | 0.198 | 0.007 | 0.710 | 0.715 | 0.005 |
| Clinique · forêt de survie | 0.194 | 0.201 | 0.007 | 0.704 | 0.709 | 0.005 |
| Clinique + PCA · Cox ridge | 0.184 | 0.194 | 0.010 | 0.740 | 0.724 | -0.016 |
| PCA seule · Cox ridge | 0.205 | 0.223 | 0.018 | 0.627 | 0.608 | -0.018 |
| Clinique + BCL2/CD47 · Cox ridge | 0.194 | 0.197 | 0.003 | 0.712 | 0.715 | 0.003 |
| Clinique + BCL2/CD47 · forêt | 0.193 | 0.201 | 0.008 | 0.709 | 0.705 | -0.004 |
| Clinique + voies biologiques · Cox ridge | 0.183 | 0.192 | 0.008 | 0.739 | 0.732 | -0.008 |
| Clinique + voies biologiques · forêt | 0.192 | 0.197 | 0.005 | 0.713 | 0.708 | -0.005 |
| Clinique + protéome · Cox Elastic Net | 0.206 | 0.192 | -0.014 | 0.692 | 0.727 | 0.035 |
| Protéome seul · Cox Elastic Net | 0.236 | 0.220 | -0.016 | 0.622 | 0.661 | 0.039 |
| Protéome seul · forêt de survie | 0.210 | 0.212 | 0.002 | 0.643 | 0.643 | -0.000 |

## Horizon 18 mois — moyenne macro

| Modèle | Brier séparé | Brier regroupé | Δ Brier | AUC séparée | AUC regroupée | Δ AUC |
|---|---:|---:|---:|---:|---:|---:|
| Clinique · Cox ridge | 0.196 | 0.210 | 0.014 | 0.742 | 0.723 | -0.019 |
| Clinique · forêt de survie | 0.196 | 0.213 | 0.018 | 0.743 | 0.721 | -0.022 |
| Clinique + PCA · Cox ridge | 0.188 | 0.210 | 0.022 | 0.762 | 0.726 | -0.036 |
| PCA seule · Cox ridge | 0.215 | 0.244 | 0.029 | 0.643 | 0.623 | -0.019 |
| Clinique + BCL2/CD47 · Cox ridge | 0.198 | 0.209 | 0.011 | 0.746 | 0.721 | -0.025 |
| Clinique + BCL2/CD47 · forêt | 0.198 | 0.213 | 0.014 | 0.740 | 0.728 | -0.012 |
| Clinique + voies biologiques · Cox ridge | 0.188 | 0.205 | 0.017 | 0.762 | 0.741 | -0.021 |
| Clinique + voies biologiques · forêt | 0.200 | 0.213 | 0.013 | 0.725 | 0.722 | -0.003 |
| Clinique + protéome · Cox Elastic Net | 0.221 | 0.203 | -0.018 | 0.703 | 0.752 | 0.049 |
| Protéome seul · Cox Elastic Net | 0.245 | 0.235 | -0.010 | 0.636 | 0.697 | 0.061 |
| Protéome seul · forêt de survie | 0.219 | 0.232 | 0.012 | 0.660 | 0.642 | -0.018 |

## Horizon 24 mois — moyenne macro

| Modèle | Brier séparé | Brier regroupé | Δ Brier | AUC séparée | AUC regroupée | Δ AUC |
|---|---:|---:|---:|---:|---:|---:|
| Clinique · Cox ridge | 0.194 | 0.205 | 0.011 | 0.757 | 0.746 | -0.012 |
| Clinique · forêt de survie | 0.195 | 0.211 | 0.017 | 0.744 | 0.741 | -0.004 |
| Clinique + PCA · Cox ridge | 0.189 | 0.205 | 0.017 | 0.765 | 0.738 | -0.027 |
| PCA seule · Cox ridge | 0.216 | 0.247 | 0.031 | 0.659 | 0.632 | -0.028 |
| Clinique + BCL2/CD47 · Cox ridge | 0.196 | 0.203 | 0.007 | 0.760 | 0.740 | -0.020 |
| Clinique + BCL2/CD47 · forêt | 0.198 | 0.210 | 0.012 | 0.734 | 0.742 | 0.007 |
| Clinique + voies biologiques · Cox ridge | 0.184 | 0.198 | 0.015 | 0.769 | 0.762 | -0.007 |
| Clinique + voies biologiques · forêt | 0.198 | 0.208 | 0.010 | 0.734 | 0.745 | 0.011 |
| Clinique + protéome · Cox Elastic Net | 0.213 | 0.201 | -0.012 | 0.716 | 0.766 | 0.050 |
| Protéome seul · Cox Elastic Net | 0.230 | 0.240 | 0.010 | 0.656 | 0.699 | 0.043 |
| Protéome seul · forêt de survie | 0.220 | 0.233 | 0.013 | 0.657 | 0.647 | -0.011 |

## Découpage 12/24 — moyenne macro

| Modèle | Équilibrée séparée | Équilibrée regroupée | Écart |
|---|---:|---:|---:|
| Clinique · Cox ridge | 0.429 | 0.447 | 0.017 |
| Clinique · forêt de survie | 0.428 | 0.445 | 0.017 |
| Clinique + PCA · Cox ridge | 0.456 | 0.457 | 0.001 |
| PCA seule · Cox ridge | 0.390 | 0.352 | -0.038 |
| Clinique + BCL2/CD47 · Cox ridge | 0.431 | 0.454 | 0.023 |
| Clinique + BCL2/CD47 · forêt | 0.414 | 0.448 | 0.033 |
| Clinique + voies biologiques · Cox ridge | 0.443 | 0.465 | 0.021 |
| Clinique + voies biologiques · forêt | 0.428 | 0.462 | 0.034 |
| Clinique + protéome · Cox Elastic Net | 0.403 | 0.458 | 0.055 |
| Protéome seul · Cox Elastic Net | 0.371 | 0.416 | 0.044 |
| Protéome seul · forêt de survie | 0.371 | 0.377 | 0.006 |

## Découpage 6/12/18/24 — moyenne macro

| Modèle | Équilibrée séparée | Équilibrée regroupée | Écart |
|---|---:|---:|---:|
| Clinique · Cox ridge | 0.260 | 0.251 | -0.009 |
| Clinique · forêt de survie | 0.250 | 0.247 | -0.003 |
| Clinique + PCA · Cox ridge | 0.275 | 0.264 | -0.011 |
| PCA seule · Cox ridge | 0.228 | 0.198 | -0.029 |
| Clinique + BCL2/CD47 · Cox ridge | 0.261 | 0.257 | -0.005 |
| Clinique + BCL2/CD47 · forêt | 0.251 | 0.241 | -0.010 |
| Clinique + voies biologiques · Cox ridge | 0.261 | 0.263 | 0.001 |
| Clinique + voies biologiques · forêt | 0.258 | 0.265 | 0.007 |
| Clinique + protéome · Cox Elastic Net | 0.243 | 0.265 | 0.022 |
| Protéome seul · Cox Elastic Net | 0.220 | 0.247 | 0.028 |
| Protéome seul · forêt de survie | 0.226 | 0.226 | 0.000 |

## Méthode et limites

- **Population** : 912 patients, 403 décès, 3 597 protéines initiales communes. Allemagne 252, Chine 374, BeatAML 127, CPTAC 159. Données et partitions sauvegardées dans donnees_fusionnees.joblib.
- **Comparaison appariée** : 11 variantes réentraînées séparément dans chaque étude et sur l’ensemble fusionné. Chaque patient de test est identique entre les stratégies, avec le même numéro de pli.
- **Classement** : Aucun libellé Top : ordre fixe des modèles. Les colonnes Δ indiquent regroupé moins séparé, avec le sens favorable précisé. Une moyenne macro donne le même poids aux quatre cohortes.
- **Protocoles historiques** : Nouveau protocole harmonisé sur l’intersection protéique, avec une grille commune. Les résultats des chantiers 1/3 ne constituent pas des comparateurs appariés, car leurs entrées, plis et réglages diffèrent.
- **Mito-5 indisponible** : FAM49B/CYRIB manque dans l’intersection. Les modèles Mito-5 linéaire et forêt sont exclus et documentés, sans remplacement par un panel à quatre protéines.
- **Modèles PCA** : pca_linear et pca_combined historiques sont regroupés sous clinique + PCA Cox. PCA protéines seules reste une variante distincte.
- **Validation** : Une validation imbriquée 5 × 3. Stratification par plateforme et décès dans chaque cohorte. Sélection interne par Uno36, moyenne macro des études pour le regroupé. Pas de sélection après lecture des résultats externes.
- **Prétraitement** : Disponibilité ≥80 % et variance non nulle par plateforme, médianes, standardisation et PCA appris seulement sur les entraînements. Les filtres appris peuvent retenir des nombres de protéines différents selon la stratégie.
- **Variables cliniques** : Âge, sexe, ELN natifs et indicatrices de données manquantes. Pas d’identifiant de cohorte comme prédicteur. Versions ELN hétérogènes conservées.
- **Grilles** : Ridge : alpha 0,1/1/10/100 ; PCA 5/15 composantes et alpha 1/10 ; forêts : 100 arbres, feuilles 5/15, sqrt ; Elastic Net : l1_ratio 0,5, fractions 1/0,5/0,2/0,1.
- **Solveur Cox** : Objectif Breslow ridge stable, vérifié contre scikit-survival. Le modèle regroupé partage effets et risque de base. Les candidats internes non convergés sont exclus et consignés.
- **Horizons** : Probabilités à 6/12/18/24 mois. Brier IPCW et AUC temporelle : censure apprise sur l’entraînement de la cohorte évaluée. Censure administrative à 48 mois comme dans les analyses sources. Moyenne des cinq plis.
- **Découpage 12/24** : Trois classes : décès ≤12 ; décès >12 à ≤24 ; survie au-delà de 24. Probabilités : 1−S12, S12−S24, S24.
- **Découpage 6/12/18/24** : Cinq classes : décès ≤6 ; >6 à ≤12 ; >12 à ≤18 ; >18 à ≤24 ; survie au-delà de 24. Différences successives des probabilités de survie.
- **Classes et censure** : Classe prédite par argmax. Censure avant 24 = indéterminée. Décès ≤24 ou suivi ≥24 = classe observable. Les scores multiclasses ne corrigent pas le biais de censure.
- **Métriques multiclasses** : Prédictions hors entraînement réunies par cohorte, une par patient. Exactitude équilibrée = moyenne des rappels ; F1 macro, log-loss et Brier multiclasse (somme des erreurs carrées, 0 à 2) disponibles en CSV.
- **Trois versus cinq classes** : Ce sont des tâches différentes. Une exactitude brute supérieure à trois classes ne prouve pas une amélioration sous-jacente. L’exactitude équilibrée ajustée est seulement un repère commun.
- **Portée des résultats** : Gains descriptifs, sans preuve de significativité ni validation externe. Une seule répétition ; les patients de test appartiennent aux études déjà connues dans l’entraînement regroupé. Ce n’est pas un test de transfert vers une nouvelle étude.
- **CPTAC** : Origine temporelle et durée de survie principale encore provisoires. Toute conclusion de regroupement incluant CPTAC reste conditionnelle à ce codage.
- **Contrôles** : 20064 prédictions ; 176 comparaisons horizons ; 88 comparaisons multiclasses. Appariement des patients et plis vérifié. 0 échec externe, 0 erreur de métrique.
- **Reproduction** : pooled_analysis.py ; summarize_pooled.py ; build_pooled.mjs. Les checkpoints permettent la reprise à code/protocole inchangés. Les incidents, choix et empreintes sont conservés.