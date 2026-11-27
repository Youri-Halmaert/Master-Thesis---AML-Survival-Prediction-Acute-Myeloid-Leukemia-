# Chantier 1 — récapitulatif des modèles

18 novembre 2026. Synthèse des résultats enregistrés, sans nouvel entraînement.

## Allemagne — survie
Allemagne — 252 patients — protocole 08 — 3 × 5 plis externes, 3 plis internes

| Modèle | Uno 36 m ↑ | Harrell ↑ | Brier 12 m ↓ | Brier 24 m ↓ |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + PCA du protéome · linéaire | 0.671 | 0.676 | 0.172 | 0.209 |
| Top 2 : Clinique + BCL2/CD47 · random forest | 0.665 | 0.673 | 0.161 | 0.205 |
| Top 3 : Clinique + voies biologiques · random forest | 0.661 | 0.667 | 0.169 | 0.210 |
| Top 4 : Clinique + Mito (5) · random forest | 0.660 | 0.668 | 0.171 | 0.211 |
| Référence clinique : Clinique · random forest | 0.651 | 0.664 | 0.170 | 0.214 |
| Référence clinique : Clinique · linéaire | 0.652 | 0.661 | 0.169 | 0.206 |

## Chine — survie
Chine — 374 patients — protocole 08 — 3 × 5 plis externes, 3 plis internes

| Modèle | Uno 36 m ↑ | Harrell ↑ | Brier 12 m ↓ | Brier 24 m ↓ |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + BCL2/CD47 · linéaire | 0.725 | 0.706 | 0.170 | 0.189 |
| Top 2 : Clinique + Mito (5) · linéaire | 0.722 | 0.706 | 0.171 | 0.193 |
| Top 3 : Clinique + PCA du protéome · linéaire | 0.720 | 0.702 | 0.172 | 0.192 |
| Top 4 : Clinique + voies biologiques · linéaire | 0.720 | 0.700 | 0.174 | 0.191 |
| Référence clinique : Clinique · linéaire | 0.723 | 0.707 | 0.171 | 0.191 |
| Référence clinique : Clinique · random forest | 0.702 | 0.689 | 0.176 | 0.201 |

## BeatAML — survie
BeatAML — 127 patients — protocole 11 — 1 × 5 plis externes, 3 plis internes

| Modèle | Uno 36 m ↑ | Harrell ↑ | Brier 12 m ↓ | Brier 24 m ↓ |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + protéome · PCA + linéaire | 0.770 | 0.775 | 0.176 | 0.162 |
| Top 2 : Clinique + protéome · linéaire | 0.747 | 0.746 | 0.218 | 0.186 |
| Top 3 : Protéome seul · PCA + linéaire | 0.692 | 0.695 | 0.215 | 0.202 |
| Top 4 : Protéome seul · linéaire | 0.637 | 0.637 | 0.264 | 0.233 |
| Référence clinique : Clinique | 0.760 | 0.760 | 0.174 | 0.168 |

## CPTAC — survie
CPTAC — 159 patients — protocole 11 — 1 × 5 plis externes, 3 plis internes

| Modèle | Uno 36 m ↑ | Harrell ↑ | Brier 12 m ↓ | Brier 24 m ↓ |
|---|---:|---:|---:|---:|
| Top 1 : Clinique + protéome · PCA + linéaire | 0.647 | 0.647 | 0.222 | 0.174 |
| Top 2 : Protéome seul · random forest | 0.593 | 0.594 | 0.242 | 0.202 |
| Top 3 : Protéome seul · PCA + linéaire | 0.587 | 0.591 | 0.235 | 0.210 |
| Top 4 : Clinique + protéome · linéaire | 0.586 | 0.592 | 0.271 | 0.194 |
| Référence clinique : Clinique | 0.621 | 0.614 | 0.236 | 0.180 |

## Allemagne — rémission CR1

| Modèle | AUC ↑ | Brier ↓ | Exactitude équilibrée ↑ | Sensibilité ↑ | Spécificité ↑ |
|---|---:|---:|---:|---:|---:|
| Top 1 : Clinique + Mito (5) · linéaire | 0.755 | 0.148 | 0.702 | 0.807 | 0.596 |
| Top 2 : Clinique + BCL2/CD47 · linéaire | 0.746 | 0.151 | 0.702 | 0.793 | 0.611 |
| Top 3 : Clinique + voies biologiques · linéaire | 0.744 | 0.151 | 0.678 | 0.737 | 0.620 |
| Top 4 : Clinique + PCA du protéome · linéaire | 0.747 | 0.153 | 0.693 | 0.754 | 0.632 |
| Référence clinique : Clinique · random forest | 0.756 | 0.152 | 0.706 | 0.768 | 0.644 |
| Référence clinique : Clinique · linéaire | 0.757 | 0.149 | 0.707 | 0.793 | 0.620 |

Chine et CPTAC : cible de rémission indisponible dans les tables analysées. BeatAML : modèles de rémission non entraînés. CR1 binaire n’est pas le délai jusqu’à la première rémission.

## Méthode et limites

- **Périmètre** : Chantier 1 uniquement : restitution des scores existants, sans réentraînement et sans nouvelle cible temporelle.
- **Sélection principale** : Quatre modèles non exclusivement cliniques par cohorte et cible ; clinique linéaire et clinique forêt conservées comme comparateurs lorsqu’elles existent.
- **Sources principales** : Allemagne : étape 08 ; Chine : étape 09, protocole 08, OS ; BeatAML/CPTAC : étape 11. Ces ensembles couvrent les comparaisons générales de familles de modèles.
- **Critère de classement** : Survie : Uno à 36 mois décroissant. CR1 : Brier croissant, conformément au critère de sélection interne du protocole 08. Égalités numériques : identifiant du modèle.
- **Lecture des écarts** : Δ Uno compare chaque modèle à la clinique de même famille (forêt ou linéaire). Les écarts sont descriptifs, sans test de significativité.
- **Interprétation du top** : Les quatre modèles peuvent être moins bons que la clinique. La sélection a posteriori des meilleurs scores n’est pas une validation indépendante.
- **Moyennes** : Moyenne non pondérée des cinq plis par répétition, puis moyenne des répétitions. Les 97 lignes ont été recalculées depuis les métriques par pli et vérifiées à 1e-10.
- **Variabilité** : Trois répétitions : écart-type et min/max des trois moyennes. Une répétition : écart-type et min/max des cinq plis. Ces dispersions ne sont pas des IC95 % et ne sont pas directement comparables entre protocoles.
- **Références historiques** : Les protocoles 06/07 et le contrôle previous_clinical sont conservés dans Résultats sources, ainsi que la stratégie inner_selected. Ils ne sont pas fusionnés au classement principal.
- **Étapes 12 à 15** : Analyses ciblées du panel commun, de deux protéines, de stabilité ou de calibration : hors classement principal des comparaisons générales. Elles pourront compléter des tableaux dédiés ; aucun classement exhaustif de tous les essais n’est revendiqué.
- **Allemagne** : 252 patients : découverte et ancienne validation regroupées. Les modèles sont évalués par validation interne ; l’ancienne validation n’est plus un test externe indépendant.
- **Chine** : 374 patients. OS uniquement pour ce tableau. La correction des lots a été fournie sur toute la cohorte. EFS est un autre critère, exclu ici.
- **BeatAML** : 127 patients de la population retenue au diagnostic initial. Ne pas confondre avec les 192 protéomes bruts. Rémission non évaluée.
- **CPTAC** : 159 patients. Durée principale : Days to last contact or death + Status, définition provisoire. La sensibilité avec la durée alternative est conservée séparément dans les sources.
- **Sensibilité CPTAC** : Clinique : Uno 0,655 ; PCA combinée : Uno 0,660 avec durée alternative, contre 0,621 et 0,647 avec la durée principale. Les deux modèles seulement ont été réentraînés pour cette sensibilité.
- **Rémission** : Les résultats allemands mesurent CR1 oui/non. Aucun résultat temporel ≤12, 12–24 ou >24 mois n’est créé. Les données absentes restent explicitement indisponibles.
- **Modèles** : Linéaire en survie : Cox. Linéaire en CR1 : régression logistique. Forêt en survie : forêt de survie ; en CR1 : forêt de classification. PCA : composantes principales.
- **Protéines** : Mito-5 et BCL2/CD47 sont ajoutées aux variables cliniques. Les noms originaux des modèles et les scores sources sont conservés dans le script de restitution.
- **Comparaisons** : Comparer au sein d’une cohorte et d’un protocole. Cohortes, suivis, plateformes, ELN et protocoles diffèrent ; les scores entre pays ne mesurent pas une supériorité générale.
- **Reproduction** : prepare_recap.py [racine_du_projet] lit les CSV sans les modifier et vérifie plis/moyennes. build_recap.mjs génère ce classeur. Sources et SHA-256 dans verification.json.
- **Mise à jour** : Ce classeur est un instantané du 18 novembre 2026. Pour mettre à jour les classements, relancer les scripts sur de nouveaux résultats validés.