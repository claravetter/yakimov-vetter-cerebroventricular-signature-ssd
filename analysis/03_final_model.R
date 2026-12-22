# Tune block sparsity on discovery data, then fit and validate each weight rule.
seed = config$final_seed
final_dir = file.path(output_dir, "model", sprintf("seed_%03d", seed))
dir.create(final_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)
learner = mlr3pipelines::ppl("mbspls_graph_learner", blocks = blocks,
  site_correction = site_correction, site_correction_methods = list(), keep_site_col = FALSE,
  ncomp = config$ncomp, performance_metric = config$performance_metric,
  permutation_test = TRUE, n_perm = config$n_perm_final, stratify_by_block = NULL,
  bootstrap = TRUE, bootstrap_selection = FALSE, align = "block_sign",
  B = config$bootstrap_reps, val_test = "permutation", val_test_n = config$validation_reps,
  selection_method = "ci", frequency_threshold = 0.6)
learner$graph$pipeops$mbspls$param_set$values$predict_weights = "raw"
learner$graph$pipeops$mbspls$param_set$values$store_train_blocks = TRUE

# The package tunes one component at a time and stops by permutation testing.
tuner = mlr3mbspls::TunerSeqMBsPLS$new(tuner = config$tuning_strategy,
  budget = config$tuner_budget, resampling = mlr3::rsmp("cv", folds = config$folds),
  parallel = "none", early_stopping = config$early_stopping,
  n_perm = config$n_perm_tuning, perm_alpha = 0.05, performance_metric = config$performance_metric)
tuning_instance = mlr3tuning::ti(task = task_train, learner = learner$clone(deep = TRUE),
  resampling = mlr3::rsmp("insample"), measure = mlr3::msr("mbspls.mac_evwt"),
  terminator = mlr3tuning::trm("evals", n_evals = 1))
tuner$optimize(tuning_instance)
c_matrix = tuning_instance$result$learner_param_vals[[1L]]$c_matrix
if (!is.matrix(c_matrix) || !ncol(c_matrix) || any(!is.finite(c_matrix))) stop("Tuner produced invalid c_matrix.")
dir.create(file.path(final_dir, "tuning"), showWarnings = FALSE)
saveRDS(tuning_instance, file.path(final_dir, "tuning", "tuning_instance.rds"))
saveRDS(list(c_matrix = c_matrix, result = tuning_instance$result,
  rng_after = .Random.seed, rng_kind = RNGkind()), file.path(final_dir, "tuning", "tuning_metadata.rds"))
utils::write.csv(c_matrix, file.path(final_dir, "tuning", "c_matrix.csv"), row.names = TRUE)

# Fit raw, confidence-interval-filtered and frequency-filtered model weights.
modes = list(raw = list(selection = "none", weights = "raw", threshold = NA_real_),
  bst_ci = list(selection = "ci", weights = "stable_ci", threshold = NA_real_))
for (threshold in config$frequency_thresholds) {
  modes[[sprintf("bst_freq_t%.1f", threshold)]] =
    list(selection = "frequency", weights = "stable_frequency", threshold = threshold)
}
weights = train_scores = val_scores = validation = train_perf = plots = list()
bootstrap_ci = bootstrap_frequency = NULL
for (mode in names(modes)) {
  spec = modes[[mode]]
  fitted = mlr3pipelines::ppl("mbspls_graph_learner", blocks = blocks,
    site_correction = site_correction, site_correction_methods = list(), keep_site_col = FALSE,
    ncomp = config$ncomp, performance_metric = config$performance_metric,
    permutation_test = TRUE, n_perm = config$n_perm_final, stratify_by_block = NULL,
    bootstrap = TRUE, bootstrap_selection = spec$selection != "none", align = "block_sign",
    B = config$bootstrap_reps, val_test = "permutation", val_test_n = config$validation_reps,
    selection_method = if (spec$selection == "frequency") "frequency" else "ci",
    frequency_threshold = if (is.na(spec$threshold)) 0.6 else spec$threshold)
  fitted$graph$pipeops$mbspls$param_set$values$predict_weights = spec$weights
  fitted$graph$pipeops$mbspls$param_set$values$store_train_blocks = TRUE
  fitted$param_set$values$mbspls.c_matrix = c_matrix
  message("Final seed ", seed, ": fitting ", mode)
  set.seed(seed)
  fitted$train(task_train)

  # Save the trained learner and its training snapshot before prediction.
  log_env = attr(fitted, "log_env")
  state = log_env$mbspls_state
  if (is.null(state)) stop("Missing final training snapshot.")
  model = fitted$model$mbspls
  selected_weights = switch(spec$selection, none = state$weights,
    ci = state$weights_stable_ci, frequency = state$weights_stable_frequency)
  if (is.null(selected_weights)) selected_weights = state$weights_stable
  selected_scores = if (spec$selection == "none") state$T_mat_train else state$T_mat_train_kept
  if (is.null(selected_scores)) selected_scores = state$T_mat_train
  weights[[mode]] = weights_table(selected_weights, seed, mode, spec$threshold)
  train_scores[[mode]] = scores_table(selected_scores, seed, mode, "train", spec$threshold)
  train_perf[[mode]] = data.table::data.table(seed = seed, mode = mode,
    component = paste0("LC", seq_along(model$obj_vec)), objective = as.numeric(model$obj_vec),
    p_value = as.numeric(model$p_values), explained_variance = as.numeric(model$ev_comp),
    weight_basis = "raw_training_weights_before_bootstrap_selection")
  if ("mbspls_bootstrap_select" %in% names(fitted$model)) {
    boot = fitted$model$mbspls_bootstrap_select
    if (is.null(bootstrap_ci) && nrow(boot$weights_ci)) bootstrap_ci = data.table::as.data.table(boot$weights_ci)
    if (is.null(bootstrap_frequency) && nrow(boot$weights_selectfreq)) bootstrap_frequency = data.table::as.data.table(boot$weights_selectfreq)
  }
  mode_dir = file.path(final_dir, "models", mode)
  dir.create(mode_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(fitted, file.path(mode_dir, "fitted_learner.rds"))
  saveRDS(list(state = state, model = model, rng_after = .Random.seed), file.path(mode_dir, "training_state.rds"))

  # Apply the fitted model to the independent validation cohort.
  set.seed(seed)
  prediction_schema = align_numeric_task(task_validation,
    fitted$state$train_task$col_info, paste0("fitted_", mode, "_training_schema"))
  data.table::fwrite(data.table::rbindlist(list(storage_alignment, prediction_schema$alignment)),
    file.path(mode_dir, "validation_storage_alignment.csv"))
  invisible(fitted$predict(prediction_schema$task))
  payload = log_env$last
  validation[[mode]] = validation_table(payload, seed, mode, spec$threshold)
  val_scores[[mode]] = scores_table(payload$T_mat, seed, mode, "val", spec$threshold)
  saveRDS(list(payload = payload, rng_after = .Random.seed), file.path(mode_dir, "validation_payload.rds"))
  if (isTRUE(config$plots)) {
    plots[[mode]] = save_model_plots(fitted, seed, mode, spec$selection,
      length(selected_weights), file.path(final_dir, "PLOTS", mode))
  }
}

# Export tables; model scores retain their fitted signs.
tables = list(weights = weights, scores_train = train_scores, scores_val = val_scores,
  validation = validation, training = train_perf)
for (name in names(tables)) tables[[name]] = data.table::rbindlist(tables[[name]], use.names = TRUE, fill = TRUE)
tables$bootstrap_ci_table = bootstrap_ci
tables$bootstrap_freq_table = bootstrap_frequency
for (name in names(tables)) {
  if (!is.null(tables[[name]])) {
    data.table::fwrite(tables[[name]], file.path(final_dir, sprintf("%s_%03d.csv", name, seed)))
  }
}
saveRDS(list(train_row_id = seq_len(nrow(data$discovery)), train_subject_id = data$discovery$subject_id,
  val_row_id = seq_len(nrow(data$validation)), val_subject_id = data$validation$subject_id_mimicss),
file.path(final_dir, "row_identity_private.rds"))

# Reverse LC1 only in the separate display-oriented score tables.
for (cohort in c("scores_train", "scores_val")) {
  oriented = data.table::copy(tables[[cohort]])
  lc1 = grep("(^|[_.])LC_?0?1($|[_.])|(^|[_.])LV_?0?1($|[_.])", names(oriented), value = TRUE)
  for (column in lc1) data.table::set(oriented, j = column, value = -oriented[[column]])
  data.table::fwrite(oriented, file.path(final_dir, sprintf("%s_oriented_%03d.csv", cohort, seed)))
}
plot_status = if (length(plots)) {
  data.table::rbindlist(plots, use.names = TRUE, fill = TRUE)
} else {
  data.table::data.table(mode = character(), plot = character(), file = character(),
    status = character(), warnings = character())
}
data.table::fwrite(plot_status, file.path(final_dir, "plot_status.csv"))
saveRDS(list(config = config, c_matrix = c_matrix, tables = tables,
  plot_status = plot_status), file.path(final_dir, "final_result.rds"))
if (config$strict_plot_errors && any(plot_status$status != "ok")) {
  stop("Some requested plots failed; see plot_status.csv. Statistical outputs are retained.")
}
final_result = list(path = final_dir, c_matrix = c_matrix,
  validation = tables$validation, plot_status = plot_status)
