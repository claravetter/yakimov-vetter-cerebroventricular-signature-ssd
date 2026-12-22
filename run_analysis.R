#!/usr/bin/env Rscript
# PLEXUS MB-sPLS analysis. In RStudio, use the repository as working directory.
entry = grep("^--file=", commandArgs(FALSE), value = TRUE)
root = if (interactive() || !length(entry)) getwd() else dirname(normalizePath(sub("^--file=", "", entry)))

# Settings: edit these paths and options, or supply --name=value arguments.
data_dir = file.path(root, "data")
output_dir = file.path(root, "results", format(Sys.time(), "%Y%m%dT%H%M%S"))
input_mode = "raw"
profile = "full"
stage = "all"
plots = TRUE
workers = 1L

# Load settings, dependencies and output handling.
source(file.path(root, "scripts", "setup_analysis.R"), local = TRUE)
tryCatch({
  # 1. Prepare the discovery and validation cohorts.
  source(file.path(root, "analysis", "01_prepare_data.R"), local = TRUE)

  # 2. Define the mlr3 tasks and the five feature blocks.
  if (length(config$stages)) source(file.path(root, "analysis", "02_tasks.R"), local = TRUE)

  # 3. Tune and fit the final models; evaluate the validation cohort.
  if ("final" %in% config$stages) source(file.path(root, "analysis", "03_final_model.R"), local = TRUE)

  # 4. Estimate performance with nested cross-validation.
  if ("nested" %in% config$stages) source(file.path(root, "analysis", "04_nested_cv.R"), local = TRUE)

  # 5. Export bootstrap-mean summaries and figures.
  if ("final" %in% config$stages) source(file.path(root, "analysis", "05_export_results.R"), local = TRUE)

  # Save the run configuration and output inventory.
  if (length(config$stages)) {
    result = list()
    if ("final" %in% config$stages) result$final = final_result
    if ("nested" %in% config$stages) result$nested = nested_result
    saveRDS(result, file.path(output_dir, "model", "model_result.rds"))
  }
  plexus_session(file.path(output_dir, "provenance"), config)
  run_status$status = "completed"
  run_status$completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  run_status$sample_sizes = c(discovery = nrow(data$discovery), validation = nrow(data$validation))
  jsonlite::write_json(run_status, file.path(output_dir, "run_status.json"), pretty = TRUE, auto_unbox = TRUE)
  plexus_output_manifest(output_dir)
  cat("Completed", profile, stage, "analysis in", output_dir, "\n")
}, error = analysis_failure, interrupt = analysis_failure)
