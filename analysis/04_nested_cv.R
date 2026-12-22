# Evaluate unfiltered model weights with nested cross-validation.
nested_dir = file.path(output_dir, "model", "nested_cv")
dir.create(nested_dir, recursive = TRUE, showWarnings = FALSE)
registry_dir = file.path(nested_dir, "registry")
if (dir.exists(registry_dir)) stop("Nested registry already exists; use a fresh output directory.")
nested_learner = mlr3pipelines::ppl("mbspls_graph_learner", blocks = blocks,
  site_correction = site_correction, site_correction_methods = list(),
  ncomp = config$ncomp, performance_metric = config$performance_metric,
  bootstrap_selection = FALSE)
nested_learner$graph$pipeops$mbspls$param_set$values$n_perm = config$n_perm_final
set.seed(config$nested_seed)
outer = mlr3::rsmp("cv", folds = config$folds)$instantiate(task_train)
outer_splits = list()
for (fold in seq_len(outer$iters)) {
  outer_splits[[fold]] = list(fold = fold, train = outer$train_set(fold), test = outer$test_set(fold))
}
saveRDS(outer_splits, file.path(nested_dir, "outer_folds.rds"))
registry = mlr3mbspls::mbspls_nested_cv_batchtools(task = task_train, graphlearner = nested_learner,
  rs_outer = outer, rs_inner = mlr3::rsmp("cv", folds = config$inner_folds),
  ncomp = config$ncomp, tuner_budget = config$tuner_budget, tuning_early_stop = config$early_stopping,
  performance_metric = config$performance_metric, n_perm_tuning = config$n_perm_tuning,
  val_test = "permutation", val_test_n = config$validation_reps, reg_dir = registry_dir,
  seed = config$nested_seed,
  cluster_function = if (config$nested_workers == 1L) {
    batchtools::makeClusterFunctionsInteractive()
  } else {
    batchtools::makeClusterFunctionsSocket(config$nested_workers)
  }, autosubmit = FALSE)
batchtools::submitJobs(reg = registry$reg)
batchtools::waitForJobs(reg = registry$reg)
if (nrow(batchtools::findErrors(reg = registry$reg)) || nrow(batchtools::findNotDone(reg = registry$reg))) {
  stop("Nested CV has incomplete or failed folds; inspect registry logs.")
}
nested = mlr3mbspls::collect_mbspls_nested_cv(ids = registry$ids, reg = registry$reg)
if (nrow(nested$results) != config$folds ||
  !setequal(nested$results$split, seq_len(config$folds)) || anyDuplicated(nested$results$split)) {
  stop("Nested CV split identifiers are incomplete or duplicated.")
}
if (any(!is.finite(nested$results$mac_lv1_test)) || any(!is.finite(nested$results$mac_evwt_test))) {
  stop("Nested CV returned non-finite held-out MAC values.")
}
if (length(nested$payloads) != config$folds || length(nested$c_mats) != config$folds) {
  stop("Nested CV is missing validation payloads or tuned c-matrices.")
}
for (fold in seq_len(config$folds)) {
  fold_matrix = nested$c_mats[[fold]]
  if (is.null(nested$payloads[[fold]]) || !is.matrix(fold_matrix) ||
    ncol(fold_matrix) == 0L || any(!is.finite(fold_matrix))) {
    stop("Nested CV is missing a validation payload or valid tuned c-matrix.")
  }
}
saveRDS(list(graph_selection = "raw; bootstrap_selection=FALSE", package_version = "0.2.7",
  outer_seed = config$nested_seed, job_seeds = config$nested_seed + seq_len(config$folds)),
file.path(nested_dir, "nested_design.rds"))
saveRDS(nested, file.path(nested_dir, "nested_cv_result.rds"))
data.table::fwrite(nested$results, file.path(nested_dir, "outer_fold_metrics.csv"))
data.table::fwrite(nested$summary_table, file.path(nested_dir, "nested_summary.csv"))
nested_result = list(path = nested_dir, summary = nested$summary_table)
