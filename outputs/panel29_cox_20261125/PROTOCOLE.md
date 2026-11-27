# German clinical + 29 protein Cox, frozen before scores, 2026-11-25

252 patients, 98 deaths. Fixed union of the 23 matched literature proteins and CD47, FAM49B/CYRIB, CSK, NUP88, TPR, MRPL19. BCL2 already included. Primary model: age, sex, ELN (two indicators) plus all 29 abundances, no cohort predictor. Protein normalization by German platform on training patients only; clinical standardization and ELN mode from training. Published imputed matrices unchanged.

Cox ridge penalizing all predictors; alpha 100, 10, 1, 0.1, 0.01. Reuse all archived outer AND inner splits from step 08: 3 repeats x 5 outer x 3 inner. Select maximum mean inner Uno36, all three inner folds must succeed, strongest penalty wins exact ties. No selection using outer test outcomes. No feature selection. Numerical failures logged.

Prespecified sensitivity: panel29 plus clinical plus cohort indicator. Matched control: clinical age/sex/ELN only. Pipeline verification: reproduce historical clinical Cox including cohort, tuning, predictions and metrics.

Uno36 uses administrative censoring at 48 months; Harrell uses full durations. Brier IPCW at 6/12/18/24 months using pooled training censoring, identical to archived comparators. Mean across 5 folds then 3 repeats. No pooling of risks across folds. No naive significance tests treating dependent folds as independent.

Compare with all six German rows supplied by user, including their cohort covariate. Primary model intentionally omits that predictor per user request; sensitivity restores identical adjustment. Exploratory internal evaluation: historical panels partly derived from these cohorts, published whole-cohort imputation, no new external validation, no deployment model.
