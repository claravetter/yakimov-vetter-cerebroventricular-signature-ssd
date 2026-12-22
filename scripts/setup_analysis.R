# Session setup shared by the main analysis and synthetic example.
.libPaths(c(file.path(root, ".local", "library"), .libPaths()))
source(file.path(root, "R", "runtime.R"), local = TRUE)
options(warn = 1)
opts = plexus_cli(commandArgs(TRUE), list(profile = profile, stage = stage,
  `input-mode` = input_mode, `data-dir` = data_dir, `output-dir` = output_dir,
  plots = tolower(as.character(plots)), workers = as.character(workers)))
if (isTRUE(opts$help)) {
  cat(paste0("PLEXUS MB-sPLS analysis\n\n",
    "Rscript run_analysis.R --data-dir=/path/to/inputs [options]\n",
    "  --profile=full|smoke\n",
    "  --stage=all|preprocess|final|nested\n",
    "  --input-mode=raw|prepared\n",
    "  --output-dir=/path/to/new/run\n",
    "  --plots=true|false\n",
    "  --workers=1\n\n",
    "Setup: Rscript scripts/bootstrap.R\n"))
  quit(status = 0L)
}
profile = opts$profile
stage = opts$stage
input_mode = opts$`input-mode`
if (!profile %in% c("full", "smoke")) stop("Unknown profile.")
if (!stage %in% c("all", "preprocess", "final", "nested")) stop("Unknown stage.")
if (!input_mode %in% c("raw", "prepared")) stop("Unknown input mode.")
if (!opts$plots %in% c("true", "false")) stop("--plots must be true or false.")
data_dir = normalizePath(opts$`data-dir`, mustWork = TRUE)
output_dir = normalizePath(opts$`output-dir`, mustWork = FALSE)
if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
  stop("Output directory is not empty. Choose a new output directory; existing results are preserved.")
}

# Computational budgets and random-number settings.
config = dget(file.path(root, "config", "analysis.R"))
config$profile = profile
config$plots = opts$plots == "true"
config$nested_workers = suppressWarnings(as.numeric(opts$workers))
config$stages = switch(stage, all = c("final", "nested"), final = "final", nested = "nested", character())
if (profile == "smoke") {
  config$ncomp = config$folds = config$inner_folds = 2L
  config$tuner_budget = 3L
  config$n_perm_tuning = config$n_perm_final = 9L
  config$bootstrap_reps = config$validation_reps = 9L
}
for (key in c("final_seed", "nested_seed", "ncomp", "folds", "inner_folds",
  "tuner_budget", "n_perm_tuning", "n_perm_final", "bootstrap_reps", "validation_reps", "nested_workers")) {
  value = config[[key]]
  if (length(value) != 1L || !is.finite(value) || value < 1 || value > .Machine$integer.max || value != trunc(value)) {
    stop("Invalid positive integer: ", key)
  }
  config[[key]] = as.integer(value)
}
if (config$folds < 2L || config$inner_folds < 2L) stop("CV requires at least two folds.")
thresholds = config$frequency_thresholds
if (!is.numeric(thresholds) || !length(thresholds) || any(!is.finite(thresholds)) ||
  any(thresholds < 0 | thresholds > 1) || anyDuplicated(sprintf("%.1f", thresholds))) {
  stop("Frequency thresholds must be in [0, 1] with distinct one-decimal output labels.")
}
for (key in c("plots", "early_stopping", "strict_plot_errors")) {
  if (!is.logical(config[[key]]) || length(config[[key]]) != 1L || is.na(config[[key]])) stop("Invalid logical: ", key)
}
if (!identical(config$performance_metric, "mac") || !identical(config$tuning_strategy, "random_search")) {
  stop("This analysis requires MAC and random-search tuning.")
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
if (!requireNamespace("jsonlite", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) {
  stop("Install the locked dependencies using scripts/bootstrap.R.")
}
if (length(config$stages)) {
  plexus_activate(root)
  source(file.path(root, "R", "model_helpers.R"), local = TRUE)
}

# Record the executed source, inputs, environment and run status.
if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Cannot create output directory: ", output_dir)
}
output_dir = normalizePath(output_dir, mustWork = TRUE)
run_status = list(status = "running", profile = profile, stage = stage,
  started_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
jsonlite::write_json(run_status, file.path(output_dir, "run_status.json"), pretty = TRUE, auto_unbox = TRUE)
analysis_failure = function(e) {
  run_status$status = if (inherits(e, "interrupt")) "interrupted" else "failed"
  run_status$error = conditionMessage(e)
  run_status$completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  try(jsonlite::write_json(run_status, file.path(output_dir, "run_status.json"),
    pretty = TRUE, auto_unbox = TRUE), silent = TRUE)
  try(plexus_output_manifest(output_dir), silent = TRUE)
  stop(e)
}
tryCatch({
  snapshot = file.path(output_dir, "provenance", "source_snapshot")
  source_files = c(file.path(root, "run_analysis.R"),
    list.files(file.path(root, "analysis"), pattern = "[.]R$", full.names = TRUE),
    list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE),
    list.files(file.path(root, "scripts"), pattern = "[.]R$", full.names = TRUE),
    list.files(file.path(root, "config"), full.names = TRUE),
    list.files(file.path(root, "tests"), pattern = "[.]R$", full.names = TRUE))
  for (f in source_files) {
    relative = substring(f, nchar(root) + 2L)
    target = file.path(snapshot, relative)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(f, target, overwrite = FALSE)) stop("Could not snapshot source: ", relative)
  }
  write.csv(plexus_hash_files(source_files, root), file.path(output_dir, "provenance", "source_hashes.csv"), row.names = FALSE)
  inputs = list.files(data_dir, pattern = "[.]csv$", full.names = TRUE)
  write.csv(plexus_hash_files(inputs), file.path(output_dir, "input_hashes.csv"), row.names = FALSE)
  plexus_session(file.path(output_dir, "provenance"), config)
}, error = analysis_failure, interrupt = analysis_failure)
