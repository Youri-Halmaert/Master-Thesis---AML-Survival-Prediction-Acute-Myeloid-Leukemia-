# Chantier 3 — catégories et horizons de survie

18 novembre 2026. 22 sélections du chantier 1, quatre cohortes, 12 698 prédictions hors entraînement (répétitions incluses).

## Allemagne — Brier IPCW

| Modèle | 6 mois | 12 mois | 18 mois | 24 mois |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + PCA du protéome · linéaire | 0.111 | 0.172 | 0.195 | 0.209 |
| Top 2 : Clinique + BCL2/CD47 · random forest | 0.104 | 0.161 | 0.181 | 0.205 |
| Top 3 : Clinique + voies biologiques · random forest | 0.102 | 0.169 | 0.190 | 0.210 |
| Top 4 : Clinique + Mito (5) · random forest | 0.106 | 0.171 | 0.193 | 0.211 |
| Référence clinique : Clinique · random forest | 0.102 | 0.170 | 0.192 | 0.214 |
| Référence clinique : Clinique · linéaire | 0.106 | 0.169 | 0.187 | 0.206 |

## Chine — Brier IPCW

| Modèle | 6 mois | 12 mois | 18 mois | 24 mois |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + BCL2/CD47 · linéaire | 0.127 | 0.170 | 0.189 | 0.189 |
| Top 2 : Clinique + Mito (5) · linéaire | 0.124 | 0.171 | 0.191 | 0.193 |
| Top 3 : Clinique + PCA du protéome · linéaire | 0.128 | 0.172 | 0.192 | 0.192 |
| Top 4 : Clinique + voies biologiques · linéaire | 0.128 | 0.174 | 0.193 | 0.191 |
| Référence clinique : Clinique · linéaire | 0.126 | 0.171 | 0.190 | 0.191 |
| Référence clinique : Clinique · random forest | 0.125 | 0.176 | 0.196 | 0.201 |

## BeatAML — Brier IPCW

| Modèle | 6 mois | 12 mois | 18 mois | 24 mois |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + protéome · PCA + linéaire | 0.181 | 0.176 | 0.173 | 0.162 |
| Top 2 : Clinique + protéome · linéaire | 0.201 | 0.218 | 0.216 | 0.186 |
| Top 3 : Protéome seul · PCA + linéaire | 0.208 | 0.215 | 0.212 | 0.202 |
| Top 4 : Protéome seul · linéaire | 0.238 | 0.264 | 0.267 | 0.233 |
| Référence clinique : Clinique | 0.163 | 0.174 | 0.167 | 0.168 |

## CPTAC — Brier IPCW

| Modèle | 6 mois | 12 mois | 18 mois | 24 mois |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + protéome · PCA + linéaire | 0.194 | 0.222 | 0.198 | 0.174 |
| Top 2 : Protéome seul · random forest | 0.192 | 0.242 | 0.219 | 0.202 |
| Top 3 : Protéome seul · PCA + linéaire | 0.201 | 0.235 | 0.217 | 0.210 |
| Top 4 : Clinique + protéome · linéaire | 0.225 | 0.271 | 0.216 | 0.194 |
| Référence clinique : Clinique | 0.198 | 0.236 | 0.205 | 0.180 |

## Effectifs des classes

| Cohorte | ≤6 | >6–12 | >12–18 | >18–24 | >24 | Indéterminés |
|---|---:|---:|---:|---:|---:|---:|
| Allemagne | 30 | 27 | 13 | 11 | 139 | 32 |
| Chine | 62 | 33 | 23 | 8 | 113 | 135 |
| BeatAML | 39 | 12 | 6 | 7 | 38 | 25 |
| CPTAC | 42 | 26 | 26 | 5 | 25 | 35 |

## Méthode et limites

- **Portée** : Survie globale, quatre cohortes. Les 22 sélections du chantier 1 restent figées : 6 Allemagne, 6 Chine, 5 BeatAML, 5 CPTAC. Aucun nouveau classement après examen des horizons.
- **Horizon et classes** : Les horizons sont 6, 12, 18, 24 mois. Cinq intervalles exclusifs : décès ≤6 ; décès >6 à ≤12 ; >12 à ≤18 ; >18 à ≤24 ; survie au-delà de 24 mois. La classe >24 ne signifie pas survie indéfinie.
- **Probabilités de classes** : P1=1−S(6) ; P2=S(6)−S(12) ; P3=S(12)−S(18) ; P4=S(18)−S(24) ; P5=S(24). Les probabilités sont positives et totalisent 1. Choix de classe par argmax, égalités résolues par le premier intervalle.
- **Modèles** : Extension des courbes de survie des modèles déjà sélectionnés. Ce n’est pas un nouvel entraînement de classifieurs ordinaires ignorant la censure. Les hyperparamètres ne sont pas optimisés pour les nouveaux horizons.
- **Allemagne / BeatAML / CPTAC** : Modèles et prétraitements sauvegardés réutilisés, sans réentraînement. Chaque patient est prédit uniquement par le modèle du pli dont il était exclu.
- **Chine** : Les checkpoints ne sauvegardaient pas les modèles. Prétraitements et modèles réentraînés sur les mêmes patients, avec les mêmes paramètres et graines, sans nouvelle recherche. Les probabilités 12/24 et risques reproduisent les archives dans la tolérance numérique.
- **Validation** : Trois répétitions × 5 plis pour Allemagne/Chine, une × 5 pour BeatAML/CPTAC. Sélection interne historique inchangée. Tous les ensembles entraînement/test sont disjoints.
- **Brier IPCW** : Erreur quadratique des probabilités de survie avec pondération de la censure. Distribution de censure apprise dans chaque entraînement. Censure administrative à 48 mois comme dans les analyses historiques. Plus faible = meilleur.
- **AUC temporelle IPCW** : AUC cumulative/dynamique à chaque horizon : décès jusqu’à t versus patients au-delà de t ; score = 1−S(t). Correction de la censure estimée sur l’entraînement. Plus élevée = meilleur classement.
- **Agrégation horizons** : Moyenne des cinq plis, puis moyenne des répétitions, comme au chantier 1. Écart-type sur les trois moyennes répétées, ou sur les cinq plis si une seule répétition ; ce n’est pas un IC95 %. Les confusions sont sommées par répétition puis moyennées.
- **Scores sur statuts connus** : Seuil décès ≥0,5 fixé à l’avance, sans optimisation sur les tests. Les censures antérieures à l’horizon sont exclues et comptées. Exactitude, sensibilité et spécificité ainsi calculées ne sont pas corrigées de la censure.
- **Censure des classes** : Un décès ≤24 mois permet d’identifier l’intervalle. Un suivi ≥24 sans décès ≤24 identifie la classe >24. Une censure avant 24 laisse la classe inconnue, même si certains intervalles précoces sont exclus.
- **Scores cinq classes** : Calcul sur toutes les prédictions hors entraînement de la répétition dont la classe est connue, puis moyenne des répétitions. Exactitude équilibrée = moyenne des rappels des cinq classes. Brier multiclasse = moyenne de la somme des cinq erreurs carrées, échelle 0 à 2. Ces scores ne sont pas corrigés de la censure.
- **Classes rares** : Une classe absente rend l’exactitude équilibrée et le F1 macro à cinq classes non estimables. Les effectifs observables sont affichés ; une classe peu représentée limite la précision.
- **Comparaisons** : Comparer des modèles au même horizon dans la même cohorte. Une baisse de Brier à 6 mois relativement à 24 mois ne prouve pas une amélioration du modèle : prévalence et difficulté changent avec l’horizon.
- **Limites** : Sélection des modèles après analyses antérieures, cohortes hétérogènes et absence de validation prospective. CPTAC conserve sa définition temporelle provisoire. Le traitement fourni des lots et imputations reste une limite des sources.
- **Vérifications** : 12 698 prédictions, 230 couples modèle/pli reproduits, 88 lignes horizon, 22 lignes cinq classes. Tous les Brier à 12/24 mois correspondent au chantier 1. Aucune métrique IPCW non estimable.
- **Fichiers** : predictions_horizons.csv : probabilités individuelles et classes (−1 = indéterminée). metrics_par_pli.csv, comparaison_horizons.csv, comparaison_classes.csv, classes_confusions.csv et effectifs_classes.csv : résultats. verification.json : contrôles et empreintes des sources.
- **Reproduction** : run_horizons.py [racine_du_projet] dans l’environnement ML .venv du projet ; prepare_confusions.py ; build_horizons.mjs avec le runtime Artifact Tool. Les fichiers sources restent inchangés.
- **Racine sources** : C:\Users\youri\Downloads\Cohort1-Germany\Projet de recherche