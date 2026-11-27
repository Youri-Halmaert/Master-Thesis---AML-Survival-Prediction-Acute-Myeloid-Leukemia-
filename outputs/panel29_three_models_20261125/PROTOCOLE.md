# Three survival models, German fixed panel29, 2026-11-25

Frozen before new scores. Same 252 German patients, 98 deaths, age/sex/ELN and 29 proteins as primary Cox ridge. No cohort predictor. Identical archived 3 repeats x 5 outer x 3 inner splits and train-only preprocessing. Published whole-cohort imputation unchanged. All 33 design columns proposed to each learner.

Boosting: Cox partial likelihood loss, tree depth 1/2, trees 100/300, learning rate .03/.1, leaf 10, subsample .8 (8 candidates). RSF: 200 trees, 8 prespecified configurations in manifest, n_jobs=2. Cox Elastic Net: l1_ratio .1/.5/.9, fractions of training-specific alpha_max 1/.5/.2/.1/.05/.01 (18 candidates), all predictors penalized, 200000 iterations max, tol 1e-7. Baseline survival fitted on outer training only. Zero coefficients allowed.

Selection within each family by mean internal Uno36, all 3 folds valid, exact ties resolved by fixed grid order. No selection or retuning based on outer scores. Three family results reported separately; choosing the best final table row is exploratory, not an unbiased evaluation of family selection.

Uno36 with administrative cap48; Harrell full times; Brier IPCW 6/12/18/24 with pooled training censoring identical to references. Mean folds then repeats. All saved Cox primary predictions and metrics reproduced against identical transformed features. Checkpoints, tuning, failures, parameters and OOF predictions retained.

Compare all three with primary panel29 Cox and the original six historical rows. Historical rows include cohort indicator; all four panel29 models omit it. Prior cohort-adjusted Cox sensitivity and matched clinical-only Cox remain in full CSV. No independent validation or claim of statistical superiority. Historical panels partly selected on same cohorts; repeated exploration limits inference.
