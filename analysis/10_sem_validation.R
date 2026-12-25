# STRUCTURAL EQUATION MODEL IN THE VALIDATION COHORT (Figure S3C, Wald test) -------------------------------------
# Description:  Multi-group SEM of the LV1 pattern scores in CDP (n = 222) and MIMICSS (n = 42), with the same model
#               structure as M0 in 08_sem_discovery.R. All paths are estimated separately in each cohort.
#               1) Joint Wald test: are the five structural paths equal in both cohorts? (robust ML, no bootstrap)
#               2) Standardized paths, indirect and total effects per cohort with 95% CIs from 5000 bootstrap draws.
#               3) Forest plot of the standardized paths.
#
# Input:        derived/cdp_posthoc.csv, derived/mimicss_posthoc.csv
# Output:       sem_validation/  SEM_multigroup_Wald_test.csv          Wald test reported in the Results
#                                SEM_multigroup_paths.csv              values shown in Figure S3C
#                                SEM_multigroup_indirect_effects.csv
#                                SEM_multigroup_forest_plot.png        Figure S3C
#
# Note:         The published Figure S3C comes from a run without a fixed seed. With the seed set here, the bootstrap
#               CIs differ slightly from the figure; the path estimates and the Wald test are identical.
#
# Author:       Yakimov, Vladislav
# Created:      2025/10/29
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(ggplot2)
library(lavaan)

out_dir <- file.path(results_dir, "sem_validation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_boot <- 5000
set.seed(20251029)                # makes the bootstrap reproducible

##### DATA #####
lv_vars <- c("LV1_prs_global", "LV1_plexus", "LV1_mri", "LV1_clinical")

# Participants with latent scores; scores are z-standardized within each cohort
read_cohort <- function(file, cohort) {
  read.csv(file.path(data_dir, "derived", file)) |>
    select(all_of(lv_vars)) |>
    filter(if_all(everything(), ~ !is.na(.x))) |>
    mutate(across(everything(), ~ as.numeric(scale(.x))), cohort = cohort)
}
df_both <- bind_rows(read_cohort("cdp_posthoc.csv", "CDP"), read_cohort("mimicss_posthoc.csv", "MIMICSS"))
print(table(df_both$cohort))

##### MODEL #####
# c(x_CDP, x_MIM) gives each path its own coefficient in each cohort
model <- '
  LV1_plexus   ~ c(a1_CDP, a1_MIM)*LV1_prs_global
  LV1_mri      ~ c(a2_CDP, a2_MIM)*LV1_prs_global
  LV1_clinical ~ c(c_CDP,  c_MIM)*LV1_prs_global + c(b1_CDP, b1_MIM)*LV1_plexus + c(b2_CDP, b2_MIM)*LV1_mri
  LV1_plexus  ~~ LV1_mri

  # Indirect and total effects of the genetic pattern on the clinical pattern, per cohort
  ind_plexus_CDP := a1_CDP*b1_CDP
  ind_mri_CDP    := a2_CDP*b2_CDP
  ind_total_CDP  := ind_plexus_CDP + ind_mri_CDP
  total_CDP      := c_CDP + ind_total_CDP
  ind_plexus_MIM := a1_MIM*b1_MIM
  ind_mri_MIM    := a2_MIM*b2_MIM
  ind_total_MIM  := ind_plexus_MIM + ind_mri_MIM
  total_MIM      := c_MIM + ind_total_MIM
'

##### 1) WALD TEST: ARE THE FIVE PATHS EQUAL IN BOTH COHORTS? #####
fit_mlr <- sem(model, data = df_both, group = "cohort", estimator = "MLR", missing = "fiml", fixed.x = FALSE)

wald <- lavTestWald(fit_mlr, constraints = '
  a1_CDP == a1_MIM
  a2_CDP == a2_MIM
  b1_CDP == b1_MIM
  b2_CDP == b2_MIM
  c_CDP  == c_MIM
')
wald <- data.frame(chisq = wald$stat, df = wald$df, p = wald$p.value)
print(wald)
write.csv(wald, file.path(out_dir, "SEM_multigroup_Wald_test.csv"), row.names = FALSE)

##### 2) ESTIMATES PER COHORT WITH BOOTSTRAP CIs #####
fit_boot <- sem(model, data = df_both, group = "cohort", missing = "fiml", fixed.x = FALSE,
                se = "bootstrap", bootstrap = n_boot)
cohort_names <- lavInspect(fit_boot, "group.label")

path_labels <- c(
  a1 = "Genetic Pattern \u2192 Cerebroventricular Pattern",
  a2 = "Genetic Pattern \u2192 Cerebral Pattern",
  b1 = "Cerebroventricular Pattern \u2192 Clinical Pattern",
  b2 = "Cerebral Pattern \u2192 Clinical Pattern",
  c  = "Genetic Pattern \u2192 Clinical Pattern (direct)"
)

# Standardized paths (values of Figure S3C)
paths <- standardizedSolution(fit_boot, ci = TRUE) |>
  filter(op == "~") |>
  transmute(cohort = cohort_names[group], path_id = sub("_(CDP|MIM)$", "", label), path = path_labels[path_id],
            est_std = est.std, se, z, p = pvalue, ci_lower = ci.lower, ci_upper = ci.upper) |>
  arrange(match(path_id, names(path_labels)), cohort)
print(paths, digits = 3)
write.csv(paths, file.path(out_dir, "SEM_multigroup_paths.csv"), row.names = FALSE)

# Indirect and total effects (bias-corrected bootstrap CIs)
effects <- parameterEstimates(fit_boot, boot.ci.type = "bca.simple") |>
  filter(op == ":=") |>
  transmute(cohort = if_else(grepl("_CDP$", lhs), "CDP", "MIMICSS"), effect = sub("_(CDP|MIM)$", "", lhs),
            est, ci_lower = ci.lower, ci_upper = ci.upper, p = pvalue)
write.csv(effects, file.path(out_dir, "SEM_multigroup_indirect_effects.csv"), row.names = FALSE)

##### 3) FOREST PLOT (Figure S3C) #####
p_forest <- ggplot(paths, aes(x = est_std, y = factor(path, levels = rev(path_labels)),
                              xmin = ci_lower, xmax = ci_upper, color = cohort, shape = cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.7) +
  scale_color_manual(values = c(CDP = "#1f77b4", MIMICSS = "#ff7f0e")) +
  labs(x = "Standardized path (\u03b2)", y = NULL, title = "Structural paths by cohort",
       subtitle = "CDP vs MIMICSS") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "SEM_multigroup_forest_plot.png"), p_forest, width = 7.2, height = 4.8, dpi = 300, bg = "white")
