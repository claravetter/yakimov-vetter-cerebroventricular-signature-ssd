# DATA PREPARATION 5: MERGE CLINICAL, MRI AND GENETIC DATA -------------------------------------------------------
# Description:  1) Joins clinical and MRI data and corrects all brain volumes for intracranial volume (proportion
#                  method: volume / eTIV * mean eTIV of the cohort). Cortical thickness and mean curvature are not
#                  corrected.
#               2) Adds the polygenic scores and ancestry components.
#               The two output files are the input of the MBSPLS analysis (analysis/01_prepare_data.R).
#
# Input:        derived/<cohort>_clinical.csv, derived/<cohort>_mri.csv, derived/<cohort>_polygenic_scores.csv
# Output:       cdp_MergedData.csv, mimicss_MergedData.csv
#
# Note:         eTIV itself is part of the correction, so EstimatedTotalIntraCranialVol has the same value (the mean
#               eTIV of the cohort) in all rows of the merged files. analysis/01_prepare_data.R divides some MRI
#               measures by this column; because it is constant, this only rescales them and does not affect the
#               MBSPLS results. Do not replace it with the individual eTIV.
#
# Author:       Roell, Lukas; Yakimov, Vladislav
# Created:      2025/01/13
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)

read_derived <- function(file) read.csv(file.path(data_dir, "derived", file))

merge_cohort <- function(cohort, id) {
  clinical <- read_derived(paste0(cohort, "_clinical.csv"))
  mri      <- read_derived(paste0(cohort, "_mri.csv"))
  prs      <- read_derived(paste0(cohort, "_polygenic_scores.csv"))

  data <- left_join(clinical, mri, by = id)      # keeps all participants with clinical data

  # 1) Correction for intracranial volume
  eTIV    <- data$EstimatedTotalIntraCranialVol
  volumes <- setdiff(names(mri), c(id, grep("_(thickness|meancurv)$", names(mri), value = TRUE)))
  data[volumes] <- lapply(data[volumes], function(x) x / eTIV * mean(eTIV, na.rm = TRUE))

  # 2) Genetic data; one CDP participant appears twice in the clinical table, only the first row is kept
  data |>
    left_join(prs, by = id) |>
    distinct(across(all_of(id)), .keep_all = TRUE)
}

merged_cdp     <- merge_cohort("cdp",     "subject_id")
merged_mimicss <- merge_cohort("mimicss", "subject_id_mimicss")

write.csv(merged_cdp,     file.path(data_dir, "cdp_MergedData.csv"),     row.names = FALSE)
write.csv(merged_mimicss, file.path(data_dir, "mimicss_MergedData.csv"), row.names = FALSE)
message("Merged data: CDP ", nrow(merged_cdp), " x ", ncol(merged_cdp),
        ", MIMICSS ", nrow(merged_mimicss), " x ", ncol(merged_mimicss))
