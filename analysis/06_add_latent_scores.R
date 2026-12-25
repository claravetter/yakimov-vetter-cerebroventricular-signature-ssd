# ADD THE MBSPLS LATENT SCORES TO THE MERGED DATA ----------------------------------------------------------------
# Description:  Builds the two data sets used by all post hoc analyses (analysis/07 to 14).
#               Discovery cohort (CDP): merged data + latent scores of the first signature (LV1) + plasma proteins.
#               Validation cohort (MIMICSS): merged data + LV1 latent scores.
#
# Input:        cdp_MergedData.csv, mimicss_MergedData.csv   from data_preparation/05_merge_modalities.R
#               raw/cdp/plasma_proteins.csv                  protein concentrations; values below the lower limit of
#                                                            detection (LLOD) are set to half the limit (*_imp)
#               in mbspls_dir (results of the MBSPLS analysis):
#               scores_train_010.csv, scores_val_010.csv     latent scores of CDP and MIMICSS, one row per participant
#                                                            and model variant (mode)
#               row_identity_private.rds                     participant IDs in the row order of the score files
# Output:       derived/cdp_posthoc.csv, derived/mimicss_posthoc.csv
#
# Note:         The scores used in the paper include the features selected in at least 50% of the bootstrap resamples
#               and are calculated with their bootstrap mean weights (Table S4), see README_posthoc.md.
#
# Author:       Yakimov, Vladislav
# Created:      2025/10/22
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(stringr)

##### LATENT SCORES #####
row_ids <- readRDS(file.path(mbspls_dir, "row_identity_private.rds"))

read_scores <- function(file) {
  read.csv(file.path(mbspls_dir, file)) |>
    filter(mode == score_mode) |>
    select(row_id, starts_with("LV1_"))
}
lv1_cdp <- read_scores("scores_train_010.csv") |>
  mutate(subject_id = row_ids$train_subject_id[row_id], .before = 1) |>
  select(-row_id)
lv1_mimicss <- read_scores("scores_val_010.csv") |>
  mutate(subject_id_mimicss = row_ids$val_subject_id[row_id], .before = 1) |>
  select(-row_id)

##### CDP #####
# SSDs and HCs. Participants without latent scores are kept, because all available protein measurements are used to
# estimate the covariate effects in 13_plasma_proteins.R.
proteins <- read.csv(file.path(data_dir, "raw/cdp/plasma_proteins.csv")) |>
  mutate(across(ends_with("_imp"), ~ suppressWarnings(as.numeric(.x))))   # one entry "< LLOD" becomes missing

cdp <- read.csv(file.path(data_dir, "cdp_MergedData.csv")) |>
  mutate(MINI_dx = str_to_upper(str_trim(MINI_dx))) |>
  filter(MINI_dx %in% c("SZ", "SZA", "HC")) |>
  left_join(lv1_cdp, by = "subject_id") |>
  left_join(proteins, by = "subject_id")

##### MIMICSS #####
# Only the participants of the validation sample
mimicss <- read.csv(file.path(data_dir, "mimicss_MergedData.csv")) |>
  inner_join(lv1_mimicss, by = "subject_id_mimicss")

message("CDP: ", sum(!is.na(cdp$LV1_plexus)), " participants with latent scores (expected: 222)")
message("MIMICSS: ", nrow(mimicss), " participants with latent scores (expected: 42)")

write.csv(cdp,     file.path(data_dir, "derived/cdp_posthoc.csv"),     row.names = FALSE)
write.csv(mimicss, file.path(data_dir, "derived/mimicss_posthoc.csv"), row.names = FALSE)
