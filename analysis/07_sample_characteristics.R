# SAMPLE CHARACTERISTICS (Table 1, Table S2) ---------------------------------------------------------------------
# Description:  Describes the discovery sample (CDP: SSDs vs HCs, Table 1) and the validation sample (MIMICSS,
#               Table S2). Only participants with MBSPLS latent scores are included.
#               Group comparisons: Welch's t-test (continuous variables) and chi-square test without continuity
#               correction (sex, smoking).
#
# Input:        derived/cdp_posthoc.csv, derived/mimicss_posthoc.csv
# Output:       sample_characteristics/table_1_cdp.csv, sample_characteristics/table_S2_mimicss.csv
#
# Author:       Yakimov, Vladislav
# Created:      2026/03/01
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(purrr)
library(stringr)

out_dir <- file.path(results_dir, "sample_characteristics")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

##### DATA #####
cdp <- read.csv(file.path(data_dir, "derived/cdp_posthoc.csv")) |>
  filter(!is.na(LV1_plexus)) |>
  mutate(Sex    = if_else(str_trim(Sex) == "m", "male", "female"),     # coded m / f / w (weiblich = female)
         smoker = if_else(smoker == 1, "yes", "no"))

mimicss <- read.csv(file.path(data_dir, "derived/mimicss_posthoc.csv")) |>
  mutate(sex              = if_else(sex == 1, "male", "female"),
         smoker           = if_else(smoker == 1, "yes", "no"),
         disease_duration = disease_duration * 12)                     # years -> months

##### FORMATTING AND TESTS #####
mean_sd <- function(x) if (all(is.na(x))) NA else sprintf("%.2f ± %.2f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
counts  <- function(x, first, second) {                                # e.g. "64:30 (68%)"
  n <- c(sum(x == first, na.rm = TRUE), sum(x == second, na.rm = TRUE))
  sprintf("%d:%d (%.0f%%)", n[1], n[2], 100 * n[1] / sum(n))
}
format_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

##### TABLE 1: CDP #####
ssd <- filter(cdp, Group == "SSD")
hc  <- filter(cdp, Group == "HC")

continuous_row <- function(label, variable, compare = TRUE) {
  data.frame(
    characteristic = label,
    SSD = mean_sd(ssd[[variable]]), n_SSD = sum(!is.na(ssd[[variable]])),
    HC  = if (compare) mean_sd(hc[[variable]]) else NA, n_HC = if (compare) sum(!is.na(hc[[variable]])) else NA,
    p   = if (compare) format_p(t.test(ssd[[variable]], hc[[variable]])$p.value) else NA
  )
}
categorical_row <- function(label, variable, first, second) {
  data.frame(
    characteristic = label,
    SSD = counts(ssd[[variable]], first, second), n_SSD = sum(!is.na(ssd[[variable]])),
    HC  = counts(hc[[variable]],  first, second), n_HC  = sum(!is.na(hc[[variable]])),
    p   = format_p(chisq.test(table(cdp[[variable]], cdp$Group), correct = FALSE)$p.value)
  )
}
diagnosis_row <- function(label, code) {
  data.frame(characteristic = label, SSD = sprintf("%d (%.0f%%)", sum(ssd$MINI_dx == code), 100 * mean(ssd$MINI_dx == code)),
             n_SSD = nrow(ssd), HC = NA, n_HC = NA, p = NA)
}

table_1 <- bind_rows(
  continuous_row("Age, years", "Age"),
  continuous_row("BMI", "BMI_kg_m_2"),
  categorical_row("Sex, male:female", "Sex", "male", "female"),
  categorical_row("Current smoking, yes:no", "smoker", "yes", "no"),
  continuous_row("Duration of illness, months", "PSY_disease_duration_months", compare = FALSE),
  continuous_row("Duration of untreated psychosis, months", "PSY_untreated_period_month", compare = FALSE),
  continuous_row("PANSS positive symptoms", "PANSS_pos"),
  continuous_row("PANSS negative symptoms", "PANSS_neg"),
  continuous_row("PANSS general symptoms", "PANSS_gen"),
  continuous_row("PANSS total score", "PANSS_total"),
  continuous_row("CPZeq, mg", "CPZ_aequivalent", compare = FALSE),
  continuous_row("GAF score", "GAF"),
  diagnosis_row("Schizophrenia", "SZ"),
  diagnosis_row("Schizoaffective disorder", "SZA")
)

##### TABLE S2: MIMICSS (all participants have schizophrenia) #####
mimicss_row <- function(label, variable) {
  data.frame(characteristic = label, value = mean_sd(mimicss[[variable]]), n = sum(!is.na(mimicss[[variable]])))
}
mimicss_counts <- function(label, variable, first, second) {
  data.frame(characteristic = label, value = counts(mimicss[[variable]], first, second),
             n = sum(!is.na(mimicss[[variable]])))
}

table_S2 <- bind_rows(
  mimicss_row("Age, years", "age_x"),
  mimicss_counts("Sex, male:female", "sex", "male", "female"),
  mimicss_counts("Current smoking, yes:no", "smoker", "yes", "no"),
  mimicss_row("Duration of illness, months", "disease_duration"),
  mimicss_row("PANSS positive symptoms", "panss_pos"),
  mimicss_row("PANSS negative symptoms", "panss_neg"),
  mimicss_row("PANSS general symptoms", "panss_gen"),
  mimicss_row("PANSS total score", "panss_total"),
  mimicss_row("CPZeq, mg", "cpz"),
  mimicss_row("GAF score", "gaf")
)

message("CDP: ", nrow(ssd), " SSDs, ", nrow(hc), " HCs; MIMICSS: ", nrow(mimicss), " patients")
print(table_1, right = FALSE)
print(table_S2, right = FALSE)
write.csv(table_1,  file.path(out_dir, "table_1_cdp.csv"),      row.names = FALSE, na = "")
write.csv(table_S2, file.path(out_dir, "table_S2_mimicss.csv"), row.names = FALSE, na = "")
