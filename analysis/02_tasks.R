# Assemble discovery and validation tasks with the same feature order.
columns = c(unlist(data$blocks, use.names = FALSE), data$covariates)
if (anyDuplicated(columns)) stop("Block features and correction covariates must be disjoint.")
if (!"MINI_dx" %in% columns) stop("Diagnostic stratification requires MINI_dx.")
for (cohort in c("discovery", "validation")) {
  if (!all(columns %in% names(data[[cohort]]))) stop("Model columns missing in ", cohort)
  if (nrow(data[[cohort]]) < 2L) stop("Insufficient model rows in ", cohort)
}
task_train = mlr3cluster::TaskClust$new(id = "plexus_mbspls_unsup",
  backend = data.table::as.data.table(data$discovery)[, columns, with = FALSE])
task_train$set_col_roles("MINI_dx", roles = c("feature", "stratum"))
task_validation = mlr3cluster::TaskClust$new(id = "plexus_mbspls_unsup",
  backend = data.table::as.data.table(data$validation)[, columns, with = FALSE])
task_validation$set_col_roles("MINI_dx", roles = c("feature", "stratum"))
validation_schema = align_numeric_task(task_validation, task_train$col_info, "input_training_schema")
task_validation = validation_schema$task
storage_alignment = validation_schema$alignment
blocks = data$blocks
site_correction = list(prs_global = data$covariates, prs_celltype = data$covariates)
if (task_train$nrow < config$folds || task_train$nrow < config$inner_folds) {
  stop("More folds than training rows.")
}
dir.create(file.path(output_dir, "model"), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(config = config,
  task_rows = c(discovery = task_train$nrow, validation = task_validation$nrow),
  block_dimensions = lengths(blocks), correction = site_correction,
  validation_storage_alignment = storage_alignment,
  rng_kind = RNGkind(), session = utils::sessionInfo()),
file.path(output_dir, "model", "model_run_config.rds"))
