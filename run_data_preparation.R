# RUN ALL DATA PREPARATION SCRIPTS --------------------------------------------------------------------------------
# Creates cdp_MergedData.csv and mimicss_MergedData.csv in data_dir, the input files of the MBSPLS analysis
# (run_analysis.R). Working directory = repository folder; the data folder is set in config/posthoc_settings.R.

scripts <- sort(list.files("data_preparation", pattern = "^0[1-5]_.*[.]R$", full.names = TRUE))

for (script in scripts) {
  message("\n--- ", script)
  source(script, local = new.env())
}
