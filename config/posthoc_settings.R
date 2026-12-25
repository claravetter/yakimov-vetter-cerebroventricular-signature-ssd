# SETTINGS for data_preparation/ and the post hoc analyses (analysis/06 to 14) -----------------------------------
# Every script reads this file first. Run the scripts with the repository folder as working directory.

data_dir    <- "data"                            # input data and derived data sets, see README_posthoc.md
mbspls_dir  <- file.path(data_dir, "mbspls")     # results of the MBSPLS analysis: folder model/seed_010 of a run
score_mode  <- "bst_freq_t0.5"                   # MBSPLS model variant whose latent scores are used
results_dir <- "results/posthoc"                 # tables and figures

# These folders hold participant data or results derived from them and must not be uploaded (see .gitignore).

# Use the package versions installed from config/posthoc_renv.lock, if they are there (see README_posthoc.md)
if (dir.exists(".local/library_posthoc")) .libPaths(c(".local/library_posthoc", .libPaths()))
