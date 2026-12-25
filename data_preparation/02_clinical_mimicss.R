# DATA PREPARATION 2: CLINICAL DATA, MIMICSS (validation cohort) -------------------------------------------------
# Description:  Selects and renames the clinical, demographic and cognitive variables of the MIMICSS study used in
#               the paper, converts them to numbers, and removes unaffected relatives.
#
# Input:        raw/mimicss/clinical.xlsx              original MIMICSS table, one row per participant
# Output:       derived/mimicss_clinical.csv
#
# Author:       Roell, Lukas; Yakimov, Vladislav
# Created:      2025/01/06
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(stringr)
library(readxl)

dir.create(file.path(data_dir, "derived"), showWarnings = FALSE)

# New name = name in the original table
variables <- c(
  subject_id_mimicss = "sss",
  age_x              = "Age",
  sex                = "Sex",                # 1 = male, 2 = female
  smoker             = "Raucher",            # 1 = current smoker, 0 = no
  school_years       = "Schuljahre",
  training_years     = "Ausbildungsjahre",
  disease_duration   = "DOI",                # duration of illness, years
  hospitalisations   = "Hospitationen",
  cpz                = "CPZ",                # chlorpromazine equivalents, mg/day
  clozapine_current  = "CLZ",
  panss_pos          = "PANSS_pos",
  panss_neg          = "PANSS_neg",
  panss_gen          = "PANSS_gen",
  panss_total        = "PANSS_total",
  cgi                = "CGI",
  gaf                = "GAF",
  vlmt_summeDg1_5    = "VLMT_SummeDg1_5",    # Verbal Learning Memory Test, sum of trials 1 to 5
  zns_summe          = "ZNS_Summe",          # digit span test, sum score
  zst                = "ZST",                # digit symbol substitution test
  tmt_a              = "TMT_A_s",            # Trail Making Test A, seconds
  tmt_b              = "TMT_B_s"             # Trail Making Test B, seconds
)

mimicss <- read_excel(file.path(data_dir, "raw/mimicss/clinical.xlsx")) |>
  select(all_of(variables)) |>
  mutate(
    # e.g. "SCZ_SP_999" -> "SCZSP999": remove separators, keep the letters and the first three digits
    subject_id_mimicss = subject_id_mimicss |>
      str_trim() |> str_remove_all("[-_]") |> str_extract("[A-Za-z]+\\d{3}"),
    # missing values are written as the text "NA" in the original table
    across(-subject_id_mimicss, ~ as.numeric(na_if(as.character(.x), "NA")))
  ) |>
  filter(!str_starts(subject_id_mimicss, "SCZUR")) |>   # SCZUR = unaffected relatives (other project)
  arrange(subject_id_mimicss)

write.csv(mimicss, file.path(data_dir, "derived/mimicss_clinical.csv"), row.names = FALSE)
message("MIMICSS clinical data: ", nrow(mimicss), " rows")
