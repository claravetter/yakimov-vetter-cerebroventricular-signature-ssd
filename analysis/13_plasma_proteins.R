# SIGNATURE PATTERNS AND PLASMA PROTEINS (Figure 4C and D, Tables S10 and S11, Figures S7 and S8) ------------------
# Description:  Exploratory associations between the LV1 pattern scores and six plasma proteins (beta-NGF, BDNF, hsCRP,
#               NfL, NT-3, S100B) in the CDP discovery cohort.
#               1) Adjustment of the protein concentrations for age, sex, BMI and smoking status.
#               2) Spearman correlations, SSDs and HCs pooled, FDR across all 24 pattern-protein tests.
#               3) Pattern x group interaction models (HC = reference), FDR across all 24 interaction terms, and
#                  group-specific slopes.
#
# Input:        derived/cdp_posthoc.csv
# Output:       plasma_proteins/  proteins_spearman_fdr.csv                    Table S10
#                                 proteins_group_interaction.csv               Table S11
#                                 proteins_covariate_adjustment.csv            sample sizes of the adjustment models
#                                 proteins_heatmap.png                         Figure 4C
#                                 hsCRP_cerebral_by_group.png                  Figure 4D
#                                 proteins_scatter_wholecohort_AB / _CD.png    Figure S7
#                                 proteins_scatter_by_group_AB / _CD.png       Figure S8
#
# Notes:        - The sign of LV1 is arbitrary in MBSPLS. All four scores are multiplied by -1 so that higher
#                 cerebroventricular scores indicate larger ventricular and choroid plexus volumes.
#               - The scores are z-standardized in the full sample (n = 222), as in the SEM.
#               - The covariate effects are estimated in all CDP participants with protein data, including those
#                 without latent scores. The residuals are z-standardized in that sample; all further analyses use
#                 the participants with latent scores.
#
# Author:       Yakimov, Vladislav
# Created:      2025/02/07
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tidyr)

out_dir <- file.path(results_dir, "plasma_proteins")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Signature patterns (column name -> label used in tables and figures)
pattern_labels <- c(
  LV1_prs_global = "Genetic Pattern",
  LV1_plexus     = "Cerebroventricular Pattern",
  LV1_mri        = "Cerebral Pattern",
  LV1_clinical   = "Clinical Pattern"
)
lv_vars <- names(pattern_labels)

# Plasma proteins (column name -> label used in tables and figures)
protein_labels <- c(
  B_NGF_imp           = "β-NGF",
  BDNF_imp            = "BDNF",
  hsCRP_imp           = "hsCRP",
  NEUROFILAMENT_L_imp = "NfL",
  NEUROTROPHIN_3_imp  = "NT-3",
  SB100_imp           = "S100B"
)
protein_vars <- names(protein_labels)

covariates  <- c("Age", "Sex", "BMI_kg_m_2", "smoker")
group_cols  <- c(HC = "#1F78B4", SSD = "#E31A1C")


##### DATA #####
df <- read.csv(file.path(data_dir, "derived/cdp_posthoc.csv")) |>
  mutate(Group  = factor(Group, levels = c("HC", "SSD")),
         Sex    = factor(if_else(str_trim(Sex) == "m", "male", "female")),   # coded m / f / w (weiblich = female)
         smoker = factor(smoker))                                            # 1 = current smoker, 0 = no


##### 1) COVARIATE ADJUSTMENT #####
# Each protein is regressed on age, sex, BMI and smoking status in all participants with protein data
# (see Notes in the header); the residuals are z-standardized.
# na.exclude keeps residuals aligned with the rows of df (participants without data get NA).
adjustment_summary <- list()
for (p in protein_vars) {
  fit <- lm(reformulate(covariates, response = p), data = df, na.action = na.exclude)
  df[[paste0(p, "_resid_z")]] <- as.numeric(scale(residuals(fit)))
  adjustment_summary[[p]] <- data.frame(protein = protein_labels[[p]], n_used = nobs(fit),
                                        r_squared = summary(fit)$r.squared)
}
adjustment_summary <- bind_rows(adjustment_summary)
print(adjustment_summary)
write.csv(adjustment_summary, file.path(out_dir, "proteins_covariate_adjustment.csv"), row.names = FALSE)

# Analysis sample: participants with MBSPLS pattern scores. Orient and z-standardize the scores.
df <- df |>
  filter(if_any(all_of(lv_vars), ~ !is.na(.x))) |>
  mutate(across(all_of(lv_vars), ~ as.numeric(scale(-.x))))

message("N = ", nrow(df), " participants with pattern scores (HC = ", sum(df$Group == "HC", na.rm = TRUE),
        ", SSD = ", sum(df$Group == "SSD", na.rm = TRUE), ")")

# Long format used by the figures: one row per participant x pattern x protein
plot_long <- expand_grid(lv = lv_vars, protein = protein_vars) |>
  pmap_dfr(function(lv, protein) {
    data.frame(lv = lv, protein = protein, Group = df$Group,
               x = df[[lv]], y = df[[paste0(protein, "_resid_z")]])
  }) |>
  filter(complete.cases(x, y, Group))

# FDR-corrected p values shown in the figures (labelled "p", as in the manuscript)
format_p <- function(q) ifelse(q < 0.001, "p < 0.001", sprintf("p = %.3f", q))


##### 2) WHOLE-COHORT SPEARMAN CORRELATIONS (Table S10) AND HEATMAP (Figure 4C) #####
spearman_test <- function(x, y) {
  ok <- complete.cases(x, y)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.frame(n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
}

protein_cor <- expand_grid(lv = lv_vars, protein = protein_vars) |>
  mutate(res = map2(lv, protein, ~ spearman_test(df[[.x]], df[[paste0(.y, "_resid_z")]]))) |>
  unnest(res) |>
  mutate(
    q_fdr         = p.adjust(p, method = "BH"),                # FDR across all 24 tests
    pattern_label = pattern_labels[lv],
    protein_label = protein_labels[protein]
  )

write.csv(
  protein_cor |> select(pattern = pattern_label, protein = protein_label, n, rho, p, q_fdr),
  file.path(out_dir, "proteins_spearman_fdr.csv"), row.names = FALSE
)

p_heat <- protein_cor |>
  mutate(
    pattern_label = factor(pattern_label, levels = pattern_labels),
    protein_label = factor(protein_label, levels = rev(protein_labels)),
    cell_text     = ifelse(q_fdr < 0.05, format_p(q_fdr), "")
  ) |>
  ggplot(aes(x = pattern_label, y = protein_label, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = cell_text), colour = "white", fontface = "bold", size = 4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-0.4, 0.4), oob = scales::squish, name = "Spearman ρ") +
  scale_x_discrete(labels = function(x) sub(" Pattern", "\nPattern", x)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text  = element_text(face = "bold", colour = "black"))

ggsave(file.path(out_dir, "proteins_heatmap.png"), p_heat, width = 7.5, height = 5, dpi = 300, bg = "white")


##### 3) PATTERN x GROUP INTERACTION MODELS (Table S11) #####
# protein (adjusted, z) ~ latent score (z) * Group, HC as reference.
# The interaction term is the difference in slope between SSDs and HCs; group-specific slopes are linear
# combinations of the model coefficients (HC: latent score; SSD: latent score + interaction).
fit_interaction <- function(lv, protein) {
  d <- data.frame(y = df[[paste0(protein, "_resid_z")]], x = df[[lv]], Group = df$Group) |>
    filter(complete.cases(y, x, Group))
  fit   <- lm(y ~ x * Group, data = d)
  b     <- coef(fit)
  V     <- vcov(fit)
  dfres <- fit$df.residual
  tcrit <- qt(0.975, dfres)

  terms <- c("x", "x:GroupSSD")
  L     <- rbind(HC = c(1, 0), SSD = c(1, 1))
  slope    <- drop(L %*% b[terms])
  slope_se <- sqrt(diag(L %*% V[terms, terms] %*% t(L)))
  slope_p  <- 2 * pt(-abs(slope / slope_se), dfres)

  int_se <- sqrt(V["x:GroupSSD", "x:GroupSSD"])
  data.frame(
    lv = lv, protein = protein,
    n = nrow(d), n_HC = sum(d$Group == "HC"), n_SSD = sum(d$Group == "SSD"),
    beta_int = b[["x:GroupSSD"]], se_int = int_se, t_int = b[["x:GroupSSD"]] / int_se,
    ci_low_int = b[["x:GroupSSD"]] - tcrit * int_se, ci_high_int = b[["x:GroupSSD"]] + tcrit * int_se,
    p_int = 2 * pt(-abs(b[["x:GroupSSD"]] / int_se), dfres),
    slope_HC  = slope[1], slope_HC_ci_low  = slope[1] - tcrit * slope_se[1],
    slope_HC_ci_high  = slope[1] + tcrit * slope_se[1], slope_HC_p  = slope_p[1],
    slope_SSD = slope[2], slope_SSD_ci_low = slope[2] - tcrit * slope_se[2],
    slope_SSD_ci_high = slope[2] + tcrit * slope_se[2], slope_SSD_p = slope_p[2],
    row.names = NULL
  )
}

protein_int <- expand_grid(lv = lv_vars, protein = protein_vars) |>
  pmap_dfr(fit_interaction) |>
  mutate(
    q_int         = p.adjust(p_int, method = "BH"),            # FDR across all 24 interaction terms
    pattern_label = pattern_labels[lv],
    protein_label = protein_labels[protein]
  )

print(protein_int |> filter(q_int < 0.05) |>
        select(pattern_label, protein_label, beta_int, p_int, q_int, slope_HC, slope_SSD))
write.csv(
  protein_int |> select(pattern = pattern_label, protein = protein_label, n:slope_SSD_p, q_int) |>
    relocate(q_int, .after = p_int),
  file.path(out_dir, "proteins_group_interaction.csv"), row.names = FALSE
)


##### 4) SCATTERPLOTS: WHOLE COHORT (Figure S7) AND BY GROUP (Figure S8) #####
# One panel per signature pattern, one facet per protein.
# by_group = FALSE: pooled sample, FDR-corrected p of the Spearman correlations (Figure S7).
# by_group = TRUE:  separate fits for HCs and SSDs, FDR-corrected p of the interaction terms (Figure S8).
# p values are shown where FDR-corrected p < 0.05.
scatter_panel <- function(lv, tag, by_group = FALSE) {
  stats <- if (by_group) protein_int else protein_cor
  stats <- stats |>
    filter(lv == !!lv) |>
    mutate(q = if (by_group) q_int else q_fdr,
           strip  = sprintf("%s (n = %d)", protein_label, n),
           q_text = ifelse(q < 0.05, format_p(q), "")) |>
    arrange(match(protein, protein_vars)) |>
    mutate(strip = factor(strip, levels = strip))

  dat <- plot_long |>
    filter(lv == !!lv) |>
    left_join(select(stats, protein, strip), by = "protein")

  p <- if (by_group) {
    ggplot(dat, aes(x = x, y = y, colour = Group)) +
      geom_point(alpha = 0.6, size = 1.3) +
      geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.7, alpha = 0.2) +
      scale_colour_manual(values = group_cols, name = NULL)
  } else {
    ggplot(dat, aes(x = x, y = y)) +
      geom_point(colour = "#4E7FB0", alpha = 0.7, size = 1.3) +
      geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                  colour = "#E8791E", fill = "#F5C9A0", linewidth = 0.7)
  }

  p +
    geom_text(data = stats, aes(label = q_text), x = Inf, y = Inf,
              hjust = 1.05, vjust = 1.5, size = 3.5, inherit.aes = FALSE) +
    facet_wrap(~ strip, ncol = 2, scales = "free_y") +
    labs(x = paste(sub(" Pattern", "", pattern_labels[[lv]]), "Latent Score (z)"),
         y = "Protein concentration (adjusted, z)",
         title = paste0(tag, ") ", pattern_labels[[lv]])) +
    theme_minimal(base_size = 11) +
    theme(strip.text       = element_text(face = "bold", size = 9),
          plot.title       = element_text(face = "bold", size = 13),
          panel.grid.minor = element_blank(),
          legend.position  = "bottom")
}

for (by_group in c(FALSE, TRUE)) {
  stub <- if (by_group) "proteins_scatter_by_group" else "proteins_scatter_wholecohort"
  fig_ab <- scatter_panel("LV1_clinical", "A", by_group) / scatter_panel("LV1_mri", "B", by_group)
  fig_cd <- scatter_panel("LV1_plexus",   "C", by_group) / scatter_panel("LV1_prs_global", "D", by_group)
  ggsave(file.path(out_dir, paste0(stub, "_AB.png")), fig_ab, width = 11, height = 13.5, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(stub, "_CD.png")), fig_cd, width = 11, height = 13.5, dpi = 300, bg = "white")
}


##### 5) hsCRP AND THE CEREBRAL PATTERN BY GROUP (Figure 4D) #####
p_crp <- plot_long |>
  filter(lv == "LV1_mri", protein == "hsCRP_imp") |>
  ggplot(aes(x = x, y = y, colour = Group)) +
  geom_point(alpha = 0.6, size = 1.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.8, alpha = 0.2) +
  scale_colour_manual(values = group_cols, name = NULL) +
  labs(x = "Cerebral Latent Score (z)", y = "hsCRP (adjusted, z)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")

ggsave(file.path(out_dir, "hsCRP_cerebral_by_group.png"), p_crp, width = 6, height = 4.5, dpi = 300, bg = "white")
