#!/usr/bin/env Rscript
# Run the numbered model stages using synthetic participants.
entry = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root = dirname(dirname(normalizePath(entry)))
data_dir = file.path(root, "data")
output_dir = file.path(root, "results", "synthetic_demo")
input_mode = "raw"
profile = "smoke"
stage = "all"
plots = TRUE
workers = 1L
args = commandArgs(TRUE)
if (any(args %in% c("--help", "-h"))) {
  cat("Rscript scripts/run_demo.R [--output-dir=/path/to/new/run] [--plots=true|false] [--workers=1]\n")
  quit(status = 0L)
}
if (any(!grepl("^--(output-dir|plots|workers)=.+$", args))) {
  stop("The synthetic example accepts only --output-dir, --plots and --workers; it always uses the smoke profile and all stages.")
}
source(file.path(root, "scripts", "setup_analysis.R"), local = TRUE)
run_status$synthetic = TRUE
jsonlite::write_json(run_status, file.path(output_dir, "run_status.json"), pretty = TRUE, auto_unbox = TRUE)
tryCatch({
  source(file.path(root, "tests", "helpers.R"), local = TRUE)
  data = plexus_synthetic_data()
  source(file.path(root, "analysis", "02_tasks.R"), local = TRUE)
  source(file.path(root, "analysis", "03_final_model.R"), local = TRUE)
  source(file.path(root, "analysis", "04_nested_cv.R"), local = TRUE)
  source(file.path(root, "analysis", "05_export_results.R"), local = TRUE)
  saveRDS(list(final = final_result, nested = nested_result), file.path(output_dir, "model", "model_result.rds"))
  plexus_session(file.path(output_dir, "provenance"), config)
  run_status$status = "completed"
  run_status$completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  run_status$sample_sizes = c(discovery = nrow(data$discovery), validation = nrow(data$validation))
  jsonlite::write_json(run_status, file.path(output_dir, "run_status.json"), pretty = TRUE, auto_unbox = TRUE)
  plexus_output_manifest(output_dir)
  cat("Synthetic demonstration completed: final fit, nested CV and plots.\n")
}, error = analysis_failure, interrupt = analysis_failure)
