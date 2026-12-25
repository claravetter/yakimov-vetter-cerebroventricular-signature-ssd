# STRUCTURAL EQUATION MODELS, DISCOVERY COHORT (Figure 3B, Figure S3B, Tables S5.1 to S5.3) -----------------------
# Description:  Path models (SEM) of the LV1 pattern scores in the CDP discovery cohort (SSDs and HCs pooled, n = 222).
#               1) Primary model (M0): genetic pattern -> cerebroventricular and cerebral patterns (parallel,
#                  with residual covariance) -> clinical pattern, plus a direct genetic -> clinical path.
#                  Standard errors and confidence intervals from 5000 nonparametric bootstrap draws.
#               2) Alternative models (M1 to M4), each nested in the saturated model M0, compared by
#                  likelihood-ratio tests, AIC (primary criterion) and BIC.
#               3) Added-variable plot for each path of M0.
#               The path diagrams (Figure 3A, Figure S4) are drawn by 09_sem_path_diagrams.R from the tables saved here.
#
# Input:        derived/cdp_posthoc.csv
# Output:       sem_discovery/  SEM_M0_parameters.csv, SEM_M0_r2.csv             Table S5.1
#                               SEM_alternative_models_parameters.csv            Table S5.2
#                               SEM_model_comparison.csv                         Table S5.3
#                               figs/SEM_M0_path_*.png                           Figure 3B, Figure S3B
#
# Notes:        - Use lavaan 0.6-20. From version 0.7 on, lavaan calculates the bootstrap standard errors of the
#                 standardized solution differently, which slightly changes SEs, CIs and p values of M0.
#               - The scores keep the sign of the MBSPLS output. Reversing the sign of all four scores, as done in
#                 the other post hoc scripts, does not change any estimate.
#
# Author:       Yakimov, Vladislav
# Created:      2025/10/22
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(ggplot2)
library(lavaan)

out_dir <- file.path(results_dir, "sem_discovery")
dir.create(file.path(out_dir, "figs"), showWarnings = FALSE, recursive = TRUE)

n_boot <- 5000                    # bootstrap draws for M0
set.seed(20251022)                # makes the bootstrap reproducible

##### DATA #####
lv_vars <- c("LV1_prs_global", "LV1_plexus", "LV1_mri", "LV1_clinical")

df_cdp <- read.csv(file.path(data_dir, "derived/cdp_posthoc.csv"))
df_sem <- df_cdp[, c("subject_id", lv_vars)]
df_sem <- df_sem[rowSums(!is.na(df_sem[, lv_vars])) > 0, ]   # participants with MBSPLS pattern scores

# Correlation of the two genetic patterns (reason for using only the global genetic pattern in the SEM)
r_genetic <- cor(df_cdp$LV1_prs_global, df_cdp$LV1_prs_celltype, use = "complete.obs")
message("Correlation of the global and partitioned genetic patterns: r = ", round(r_genetic, 2))

# z-standardize pattern scores
df_sem[lv_vars] <- lapply(df_sem[lv_vars], function(x) as.numeric(scale(x)))

message("N = ", nrow(df_sem), " participants; complete cases = ", sum(complete.cases(df_sem[lv_vars])))

# Labels for tables and figures
label_map <- c(
  LV1_prs_global = "Genetic Pattern",
  LV1_plexus     = "Cerebroventricular Pattern",
  LV1_mri        = "Cerebral Pattern",
  LV1_clinical   = "Clinical Pattern"
)


##### 1) PRIMARY MODEL (M0) #####
# Saturated (just-identified, df = 0) model: global fit indices are not informative for M0.
model_M0 <- '
  # Regressions
  LV1_plexus   ~ a1g*LV1_prs_global
  LV1_mri      ~ a2g*LV1_prs_global
  LV1_clinical ~ cprime*LV1_prs_global + b1*LV1_plexus + b2*LV1_mri

  # Residual covariance between the two neuroimaging patterns
  LV1_plexus ~~ LV1_mri

  # Indirect and total effects of the genetic pattern on the clinical pattern
  ind_plexus_global := a1g*b1
  ind_mri_global    := a2g*b2
  ind_total_global  := ind_plexus_global + ind_mri_global
  total_global      := cprime + ind_total_global
'

fit_M0 <- sem(
  model     = model_M0,
  data      = df_sem,
  missing   = "fiml",
  fixed.x   = FALSE,
  se        = "bootstrap",
  bootstrap = n_boot
)

# Unstandardized estimates with bias-corrected bootstrap CIs
pe <- parameterEstimates(fit_M0, standardized = TRUE, ci = TRUE, boot.ci.type = "bca.simple")

# Standardized solution (SEs from the bootstrap covariance matrix via the delta method)
ss <- standardizedSolution(fit_M0, ci = TRUE) |>
  select(lhs, op, rhs, est.std, se, z, pvalue, ci.lower, ci.upper) |>
  rename(est_std = est.std, se_std = se, z_std = z, p_std = pvalue,
         ci.lower.std = ci.lower, ci.upper.std = ci.upper)

params_M0 <- left_join(pe, ss, by = c("lhs", "op", "rhs")) |>
  mutate(se_method = paste0("bootstrap (", n_boot, " draws)"))

r2_M0 <- data.frame(variable = names(lavInspect(fit_M0, "r2")),
                    r2       = as.numeric(lavInspect(fit_M0, "r2")))

print(params_M0 |> filter(op %in% c("~", "~~", ":="), lhs != rhs) |>
        select(lhs, op, rhs, est_std, se_std, z_std, ci.lower.std, ci.upper.std, p_std), digits = 3)
write.csv(params_M0, file.path(out_dir, "SEM_M0_parameters.csv"), row.names = FALSE)
write.csv(r2_M0,     file.path(out_dir, "SEM_M0_r2.csv"),         row.names = FALSE)


##### 2) ALTERNATIVE MODELS #####
# Each alternative model restricts M0 according to a competing hypothesis. Because M0 is saturated,
# the chi-square of each alternative model is its likelihood-ratio test against M0.
# Model comparison relies on fit statistics (chi-square, AIC, BIC), which do not depend on how standard
# errors are computed. All models in this section, including the M0 reference, are therefore fitted with
# standard ML standard errors (no bootstrap). Path estimates of M0 for reporting are taken from section 1
# (bootstrap SEs); the M0 refit here is used only as the reference for the fit comparison.
# Models with reversed path directions are statistically equivalent to M0 and therefore not tested.
models <- list(
  M0 = list(
    hypothesis = "Saturated reference model (primary analysis)",
    syntax = '
      LV1_plexus   ~ LV1_prs_global
      LV1_mri      ~ LV1_prs_global
      LV1_clinical ~ LV1_prs_global + LV1_plexus + LV1_mri
      LV1_plexus  ~~ LV1_mri'),
  M1 = list(
    hypothesis = "Cascade: the genetic pattern relates to the clinical pattern only via the neuroimaging patterns",
    syntax = '
      LV1_plexus   ~ LV1_prs_global
      LV1_mri      ~ LV1_prs_global
      LV1_clinical ~ 0*LV1_prs_global + LV1_plexus + LV1_mri
      LV1_plexus  ~~ LV1_mri'),
  M2 = list(
    hypothesis = "Dissociation: the cerebroventricular pattern is unrelated to the genetic pattern",
    syntax = '
      LV1_plexus   ~ 0*LV1_prs_global
      LV1_mri      ~ LV1_prs_global
      LV1_clinical ~ LV1_prs_global + LV1_plexus + LV1_mri
      LV1_plexus  ~~ LV1_mri'),
  M3 = list(
    hypothesis = "Ex vacuo: the cerebroventricular pattern follows the cerebral pattern and carries no independent clinical information",
    syntax = '
      LV1_mri      ~ LV1_prs_global
      LV1_plexus   ~ LV1_mri
      LV1_clinical ~ LV1_prs_global + LV1_mri
      LV1_plexus  ~~ 0*LV1_clinical'),   # no residual association (lavaan would add it by default)
  M4 = list(
    hypothesis = "No genetic-neuroimaging link: neither neuroimaging pattern is related to the genetic pattern",
    syntax = '
      LV1_plexus   ~ 0*LV1_prs_global
      LV1_mri      ~ 0*LV1_prs_global
      LV1_clinical ~ LV1_prs_global + LV1_plexus + LV1_mri
      LV1_plexus  ~~ LV1_mri')
)

fits <- lapply(models, function(m) sem(m$syntax, data = df_sem, missing = "fiml", fixed.x = FALSE))

# Fit statistics
comparison <- do.call(rbind, lapply(names(fits), function(k) {
  fm <- fitMeasures(fits[[k]], c("chisq", "df", "aic", "bic"))
  data.frame(model = k, hypothesis = models[[k]]$hypothesis, as.list(unclass(fm)))
}))

# Likelihood-ratio test against the saturated model M0
comparison$p_vs_M0 <- ifelse(comparison$df > 0,
                             pchisq(comparison$chisq, comparison$df, lower.tail = FALSE), NA)

# Information criteria relative to M0 and Akaike weights
comparison$delta_aic_vs_M0 <- comparison$aic - comparison$aic[comparison$model == "M0"]
comparison$delta_bic_vs_M0 <- comparison$bic - comparison$bic[comparison$model == "M0"]
rel_aic <- comparison$aic - min(comparison$aic)
comparison$akaike_weight   <- exp(-0.5 * rel_aic) / sum(exp(-0.5 * rel_aic))

print(select(comparison, -hypothesis), digits = 3)

# Standardized path estimates of the alternative models M1-M4 (standard ML SEs).
# M0 is not included here; its reported estimates are in SEM_M0_parameters.csv (bootstrap SEs).
params_alt <- do.call(rbind, lapply(setdiff(names(fits), "M0"), function(k) {
  standardizedSolution(fits[[k]]) |>
    filter(op == "~" | (op == "~~" & lhs != rhs)) |>
    mutate(model = k, .before = 1) |>
    mutate(se_method = "ML")
}))

write.csv(comparison, file.path(out_dir, "SEM_model_comparison.csv"),              row.names = FALSE)
write.csv(params_alt, file.path(out_dir, "SEM_alternative_models_parameters.csv"), row.names = FALSE)


##### 3) ADDED-VARIABLE PLOTS #####
# Outcome and predictor are both residualized on the other predictors of the same equation,
# so that the slope corresponds to the SEM coefficient.
added_plot <- function(data, y, x, controls = character(), title, p_label) {
  resid_on <- function(v) {
    if (length(controls) == 0) return(data[[v]])
    resid(lm(reformulate(controls, response = v), data = data, na.action = na.exclude))
  }
  d <- data.frame(x_res = resid_on(x), y_res = resid_on(y))
  axis_lab <- function(v) sub(" Pattern$", " Latent Score", label_map[[v]])   # e.g. "Genetic Latent Score"

  ggplot(d, aes(x_res, y_res)) +
    geom_point(alpha = 0.6, size = 1.3, color = "#2A6D95", na.rm = TRUE) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 1.2,
                color = "#8B0000", fill = "#FFC0C0", na.rm = TRUE) +
    annotate("text", x = Inf, y = Inf, label = p_label, hjust = 1.05, vjust = 1.3, size = 5) +
    labs(x = axis_lab(x), y = axis_lab(y), title = title) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", size = 14))
}

# p values: standardized solution of M0 (bootstrap SEs)
p_label_of <- function(lab) {
  p <- params_M0$p_std[params_M0$label == lab]
  ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
}
title_of <- function(code, x, y) paste0(code, ": ", label_map[[x]], " \u2192 ", label_map[[y]])

plots <- list(
  a1g    = added_plot(df_sem, "LV1_plexus", "LV1_prs_global",
                      title = title_of("a1g", "LV1_prs_global", "LV1_plexus"), p_label = p_label_of("a1g")),
  a2g    = added_plot(df_sem, "LV1_mri", "LV1_prs_global",
                      title = title_of("a2g", "LV1_prs_global", "LV1_mri"), p_label = p_label_of("a2g")),
  b1     = added_plot(df_sem, "LV1_clinical", "LV1_plexus", controls = c("LV1_prs_global", "LV1_mri"),
                      title = title_of("b1", "LV1_plexus", "LV1_clinical"), p_label = p_label_of("b1")),
  b2     = added_plot(df_sem, "LV1_clinical", "LV1_mri", controls = c("LV1_prs_global", "LV1_plexus"),
                      title = title_of("b2", "LV1_mri", "LV1_clinical"), p_label = p_label_of("b2")),
  cprime = added_plot(df_sem, "LV1_clinical", "LV1_prs_global", controls = c("LV1_plexus", "LV1_mri"),
                      title = title_of("c\u2032", "LV1_prs_global", "LV1_clinical"), p_label = p_label_of("cprime"))
)

for (k in names(plots)) {
  ggsave(file.path(out_dir, "figs", paste0("SEM_M0_path_", k, ".png")), plots[[k]],
         width = 6, height = 4, dpi = 300, bg = "white")
}
