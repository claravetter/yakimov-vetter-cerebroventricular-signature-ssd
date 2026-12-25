# DATA PREPARATION 1: CLINICAL DATA, CDP (discovery cohort) ------------------------------------------------------
# Description:  Adds the cognitive scores to the clinical and demographic data of the CDP study, excludes CDP
#               participants who also took part in MIMICSS (no overlap between the cohorts), and keeps the variables
#               used in the paper.
#
# Input:        raw/cdp/clinical.csv                   clinical and demographic data, one row per participant
#               raw/cdp/cognition_imputed.csv          cognitive scores named after the corresponding MIMICSS test:
#                                                      VLMT = BACS verbal memory, ZNS = BACS digit sequencing,
#                                                      DSST = BACS symbol coding, TMT_BminusA_regression = TMT B-A
#                                                      with missing values imputed by regression (done beforehand)
#               raw/participants_in_both_cohorts.csv   CDP_ID and MIMICSS_ID of people who took part in both studies
# Output:       derived/cdp_clinical.csv
#
# Author:       Yakimov, Vladislav
# Created:      2025/07/06
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(stringr)

dir.create(file.path(data_dir, "derived"), showWarnings = FALSE)

clinical  <- read.csv(file.path(data_dir, "raw/cdp/clinical.csv"))
cognition <- read.csv(file.path(data_dir, "raw/cdp/cognition_imputed.csv"))
overlap   <- read.csv(file.path(data_dir, "raw/participants_in_both_cohorts.csv"))

# Participant IDs contain hyphens in some files; the format used here has none
remove_hyphens <- function(id) str_remove_all(id, "-")

cdp <- clinical |>
  left_join(cognition |>
              mutate(subject_id = remove_hyphens(CDP_ID)) |>
              select(subject_id, VLMT.equivalent, ZNS.sum.equivalent, DSST.equivalent, TMT_BminusA_regression),
            by = "subject_id") |>
  filter(!subject_id %in% remove_hyphens(overlap$CDP_ID)) |>
  # variables used in the paper; the column order defines the feature order of the MBSPLS model, do not change it
  select(
    subject_id, Age, Sex, PSY_disease_duration_years, PSY_disease_duration_months, MINI_dx, Group,
    PSY_untreated_period_month, BMI_kg_m_2, smoker, CPZ_aequivalent, Clozapine_lifetime_TRS,
    PANSS_pos, PANSS_neg, PANSS_gen, PANSS_total, IDS_C, CGI_S, GAF,
    VLMT.equivalent, ZNS.sum.equivalent, DSST.equivalent, TMT_BminusA_regression
  )

write.csv(cdp, file.path(data_dir, "derived/cdp_clinical.csv"), row.names = FALSE)
message("CDP clinical data: ", nrow(cdp), " rows")
