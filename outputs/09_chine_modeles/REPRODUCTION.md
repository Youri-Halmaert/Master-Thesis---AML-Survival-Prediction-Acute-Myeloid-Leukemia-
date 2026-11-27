# Reproduire l’analyse chinoise

À exécuter depuis la racine du projet avec l’environnement `.venv` existant :

```powershell
& .venv/Scripts/python.exe scripts/run_china_models.py --endpoint OS
& .venv/Scripts/python.exe scripts/run_china_models.py --endpoint EFS
& .venv/Scripts/python.exe scripts/report_china_models.py
& .venv/Scripts/python.exe scripts/finish_china_models.py
```

Les calculs reprennent les checkpoints dont les empreintes correspondent.
`--repeat 1 --fold 1` permet de cibler une partition. Ne pas lancer deux processus
sur la même partition. Le script d’entrée force UTF-8 pour les chemins accentués
sous Windows. Le rapport exige les trente partitions et recalcule toutes les
métriques à partir des prédictions sauvegardées.

Le protocole est `PROTOCOLE_09_CHINE_MODELES.md`. Les anciens résultats allemands
et chinois restent inchangés. Le notebook lit uniquement les résultats terminés.
Le tableau Excel est une présentation des CSV et ne réentraîne pas les modèles.
