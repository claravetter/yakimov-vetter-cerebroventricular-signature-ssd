#!/usr/bin/env Rscript
# Integration tests use synthetic participants only and accept any working directory.
this_script = sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1L])
repo_root = if (!is.na(this_script)) dirname(dirname(normalizePath(this_script))) else getwd()

plexus_test_model = function(extended = identical(Sys.getenv("PLEXUS_TEST_EXTENDED"), "1")) {
  root = repo_root
  source(file.path(root, "R", "runtime.R"), local = TRUE)
  plexus_activate(root)
  packages = c("mlr3", "mlr3cluster", "mlr3pipelines", "mlr3tuning", "mlr3mbspls",
    "data.table", "bbotk", "ggplot2", "batchtools")
  for (package in packages) suppressPackageStartupMessages(library(package, character.only = TRUE))
  source(file.path(root, "R", "model_helpers.R"), local = TRUE)
  source(file.path(root, "tests", "helpers.R"), local = TRUE)
  config = dget(file.path(root, "config", "analysis.R"))
  config$ncomp = 2L
  config$folds = config$inner_folds = 2L
  config$tuner_budget = 3L
  config$n_perm_tuning = config$n_perm_final = 5L
  config$bootstrap_reps = config$validation_reps = 5L
  config$plots = extended
  config$nested_workers = 1L
  output_dir = tempfile("plexus-model-test-")
  dir.create(output_dir)
  on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  data = plexus_synthetic_data()
  source(file.path(root, "analysis", "02_tasks.R"), local = TRUE)
  stopifnot(identical(task_train$col_roles$stratum, "MINI_dx"),
    "MINI_dx" %in% task_train$feature_names, !"subject_id" %in% task_train$feature_names,
    identical(task_train$feature_names, task_validation$feature_names))

  # Align integer/double storage without rounding or changing the input task.
  schema_train = mlr3cluster::TaskClust$new("storage_train", data.frame(x = 1:6, y = as.double(2:7)))
  schema_val = mlr3cluster::TaskClust$new("storage_val", data.frame(x = as.double(c(1:5, NA)), y = 2:7))
  aligned = align_numeric_task(schema_val, schema_train$col_info, "synthetic_schema")
  stopifnot(nrow(aligned$alignment) == 2L,
    identical(aligned$task$data()$x, c(1:5, NA_integer_)),
    identical(aligned$task$data()$y, as.double(2:7)),
    identical(schema_val$data()$x, as.double(c(1:5, NA))))
  fractional = mlr3cluster::TaskClust$new("storage_fractional", data.frame(x = c(1.5, 2:6), y = 2:7))
  stopifnot(inherits(try(align_numeric_task(fractional, schema_train$col_info, "must_not_round"),
    silent = TRUE), "try-error"))

  source(file.path(root, "analysis", "03_final_model.R"), local = TRUE)
  stopifnot(setequal(unique(final_result$validation$mode), c("raw", "bst_ci", "bst_freq_t0.5")),
    all(is.finite(final_result$validation$objective)),
    all(is.finite(final_result$validation$p_value)),
    all(final_result$validation$p_value >= 0 & final_result$validation$p_value <= 1))
  for (mode in unique(final_result$validation$mode)) {
    mode_dir = file.path(final_dir, "models", mode)
    fitted = readRDS(file.path(mode_dir, "fitted_learner.rds"))
    saved_training = readRDS(file.path(mode_dir, "training_state.rds"))
    saved_validation = readRDS(file.path(mode_dir, "validation_payload.rds"))
    stopifnot(inherits(fitted, "GraphLearner"), !is.null(fitted$model$mbspls),
      !is.null(saved_training$state), !is.null(saved_validation$payload),
      nrow(saved_validation$payload$T_mat) == nrow(data$validation))
  }
  original_scores = data.table::fread(file.path(final_dir, "scores_train_010.csv"))
  oriented_scores = data.table::fread(file.path(final_dir, "scores_train_oriented_010.csv"))
  lc1 = grep("^LV1_", names(original_scores), value = TRUE)
  stopifnot(length(lc1) > 0L,
    isTRUE(all.equal(as.matrix(original_scores[, ..lc1]), -as.matrix(oriented_scores[, ..lc1]))))
  unchanged = setdiff(names(original_scores), lc1)
  stopifnot(identical(original_scores[, ..unchanged], oriented_scores[, ..unchanged]))
  if (extended) {
    stopifnot(nrow(final_result$plot_status) > 0L, all(final_result$plot_status$status == "ok"))
    source(file.path(root, "analysis", "04_nested_cv.R"), local = TRUE)
    splits = readRDS(file.path(nested_dir, "outer_folds.rds"))
    stopifnot(nrow(nested$results) == config$folds, length(splits) == config$folds)
    test_rows = integer()
    for (split in splits) {
      stopifnot(!length(intersect(split$train, split$test)))
      test_rows = c(test_rows, split$test)
    }
    stopifnot(identical(sort(test_rows), task_train$row_ids))
  } else {
    stopifnot(!length(list.files(final_dir, pattern = "\\.pdf$", recursive = TRUE)))
  }
  cat("PASS: task roles, lossless storage alignment, three model fits, saved states, p-values and score orientation.\n")
  if (extended) cat("PASS: model plots and complete disjoint outer folds.\n")
  invisible(TRUE)
}

if (sys.nframe() == 0L) plexus_test_model()
