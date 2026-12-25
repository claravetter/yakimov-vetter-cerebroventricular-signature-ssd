# RUN ALL POST HOC ANALYSES ---------------------------------------------------------------------------------------
# Runs analysis/06 to 14 and saves all tables and figures in results_dir. Takes about 3 minutes (bootstrap of the
# structural equation models). Run after run_data_preparation.R and the MBSPLS analysis (run_analysis.R).
# Working directory = repository folder; the folders are set in config/posthoc_settings.R.

source("config/posthoc_settings.R")
scripts <- sort(list.files("analysis", pattern = "^(0[6-9]|1[0-4])_.*[.]R$", full.names = TRUE))

for (script in scripts) {
  message("\n--- ", script)
  source(script, local = new.env())
}

# R and package versions of this run
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
