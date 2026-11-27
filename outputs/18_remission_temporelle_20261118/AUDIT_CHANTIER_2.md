# Chantier 2 — délai jusqu’à la première rémission

Audit du 18 novembre 2026. **Entraînement non lancé : la cible temporelle demandée n’est pas documentée dans les fichiers cliniques examinés.** Aucune date, étiquette ou métrique n’a été inventée.

## Disponibilité dans les populations analysées

| Cohorte | Patients | Délais de première rémission documentés | Obstacle |
|---|---:|---:|---|
| Allemagne | 252 | 0 | CR1 est binaire ; RFS et rechute ne donnent pas le délai jusqu’à CR1. Date de première rémission absente. |
| Chine | 374 | 0 | Pas de cible de première rémission ; date de prélèvement et EFS ne remplacent pas la date de CR. |
| BeatAML | 127 | 0 | Le dictionnaire définit la durée comme celle du traitement d’induction, pas comme le délai jusqu’à la réponse. |
| CPTAC | 159 | 0 | Table clinique sans réponse ni date de première rémission. |

Le zéro signifie qu’aucun champ documentant ce délai n’a été trouvé, pas que les patients n’ont pas obtenu de rémission.

## Vérification décisive dans BeatAML

Le dictionnaire DataDictionary définit responseDurationToInductionTx comme le nombre de jours entre le début et la fin du premier enregistrement de traitement au stade induction. Une valeur −1 indique une fin non renseignée. Ce n’est donc ni le délai jusqu’à la première rémission, ni une durée de rémission.
responseToInductionTx décrit la réponse associée à ce premier traitement ; remissionSpecimen décrit un prélèvement effectué pendant une rémission, sans en dater le début.

Population BeatAML retenue : 127 patients. Réponses enregistrées : {"Complete Response": 68, "Manquant": 27, "Refractory": 22, "Unknown": 5, "UNKNOWN": 3, "Complete Response i": 2}.
Durée de traitement : 100 valeurs numériques renseignées, dont 24 valeurs −1. Ces valeurs ne seront pas transformées en délais de rémission.

## Contrôles effectués

Inventaire des champs des cinq tables cliniques sources (les deux allemandes sont regroupées dans l’analyse), lecture du dictionnaire BeatAML, inspection des titres et des douze premières lignes de toutes les feuilles des six classeurs, dont Study participants. Les feuilles omiques ne sont pas assimilées à des tables longitudinales. Le README CPTAC désigne Table1 comme table clinique ; elle ne contient pas de rémission.
Sources et SHA-256 : verification.json. Détails : inventaire_champs.csv, definitions_beataml.csv et audit_feuilles.json.

## Définition à conserver pour la suite

- Classe 1 : première rémission observée à ≤12 mois depuis une origine définie.
- Classe 2 : première rémission observée à >12 et ≤24 mois.
- Classe 3 : première rémission observée à >24 mois.
- « Pas de rémission » nécessite une fenêtre de suivi commune ou une issue terminale clairement documentée. Une absence de rémission au dernier suivi ne démontre pas une absence définitive.
- Un patient censuré avant de pouvoir connaître sa classe reste indéterminé ; il ne devient pas un exemple négatif. Un décès avant rémission reste identifié séparément.
- Les champs CR1, RFS, EFS, OS et durée d’induction ne seront pas substitués au délai de première rémission.

## Données nécessaires

Le fichier schema_suivi_a_completer.csv décrit les champs nécessaires. gabarit_suivi_vide.csv contient uniquement leurs en-têtes, sans données synthétiques. Il faut au minimum une définition du point de départ, le délai/date de première rémission, la définition de la rémission et le suivi spécifique de cette issue, avec les décès.
Dès réception de cette table, vérifier les jointures et les effectifs de chaque classe avant de choisir un modèle et son protocole de validation. Aucun tableau de performances temporelles n’est disponible à ce stade.
