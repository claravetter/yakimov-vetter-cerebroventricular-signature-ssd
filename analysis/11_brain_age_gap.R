# SIGNATURE PATTERNS AND THE BRAIN AGE GAP (Tables S8 and S9, Figures S5 and S6) ---------------------------------
# Description:  Associations between the LV1 pattern scores and the brain age gap (BAG) in the CDP discovery cohort.
#               1) BAG = brain-predicted age (brainageR v2.1) - chronological age, adjusted for age and sex by linear
#                  regression in the pooled sample; the residuals are z-standardized.
#               2) Spearman correlations of the adjusted BAG with each pattern (SSDs and HCs pooled), FDR across the
#                  four tests (Table S8, Figure S5).
#               3) Interaction models, adjusted BAG ~ pattern score (z) * group (HC = reference), FDR across the four
#                  interaction terms, and group-specific slopes (Table S9, Figure S6).
#
# Input:        derived/cdp_posthoc.csv
#               raw/cdp/brain_age.csv    brainageR output (File, brain.predicted_age, lower.CI, upper.CI)
# Output:       brain_age_gap/  brain_age_spearman_fdr.csv            Table S8
#                               brain_age_group_interaction.csv       Table S9
#                               brain_age_scatter_wholecohort.png     Figure S5
#                               brain_age_scatter_by_group.png        Figure S6
#
# Note:         The sign of LV1 is arbitrary in MBSPLS. The scores are multiplied by -1 so that higher
#               cerebroventricular scores indicate larger ventricular and choroid plexus volumes.
#
# Author:       Yakimov, Vladislav
# Created:      2026/09/25
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(ggplot2)
library(purrr)
library(stringr)
library(tidyr)

out_dir <- file.path(results_dir, "brain_age_gap")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

pattern_labels <- c(
  LV1_clinical   = "Clinical Pattern",
  LV1_mri        = "Cerebral Pattern",
  LV1_plexus     = "Cerebroventricular Pattern",
  LV1_prs_global = "Genetic Pattern"
)
lv_vars <- names(pattern_labels)

##### DATA #####
brain_age <- read.csv(file.path(data_dir, "raw/cdp/brain_age.csv")) |>
  transmute(subject_id = File |> str_remove("^sub-") |> str_remove("_ses-.*$"),   # sub-CDPC9999_ses-t1_T1w -> CDPC9999
            brain_predicted_age = brain.predicted_age)

df <- read.csv(file.path(data_dir, "derived/cdp_posthoc.csv")) |>
  filter(!is.na(LV1_plexus)) |>
  inner_join(brain_age, by = "subject_id") |>
  mutate(Group = factor(Group, levels = c("HC", "SSD")),
         Sex   = if_else(str_trim(Sex) == "m", "male", "female"),     # coded m / f / w (weiblich = female)
         across(all_of(lv_vars), ~ -.x))                              # orientation, see note in the header

message("N = ", nrow(df), " participants with brain age (HC = ", sum(df$Group == "HC"),
        ", SSD = ", sum(df$Group == "SSD"), ")")

##### 1) BRAIN AGE GAP, ADJUSTED FOR AGE AND SEX #####
df <- mutate(df, BAG = brain_predicted_age - Age)
df$BAG_z <- as.numeric(scale(resid(lm(BAG ~ Age + Sex, data = df))))

# Participants with extreme values, whose segmentations were inspected visually (Supplementary Methods: n = 7)
message("|z| > 2.5: n = ", sum(abs(df$BAG_z) > 2.5))

##### 2) SPEARMAN CORRELATIONS, POOLED SAMPLE (Table S8) #####
spearman_test <- function(lv) {
  ct  <- cor.test(df[[lv]], df$BAG_z, method = "spearman", exact = FALSE)
  rho <- unname(ct$estimate)
  # approximate 95% CI: Fisher z-transformation with the standard error of Bonett and Wright (2000)
  ci  <- tanh(atanh(rho) + c(-1, 1) * qnorm(0.975) * sqrt((1 + rho^2 / 2) / (nrow(df) - 3)))
  data.frame(pattern = pattern_labels[[lv]], n = nrow(df), rho, ci_low = ci[1], ci_high = ci[2], p = ct$p.value)
}
bag_cor <- map(lv_vars, spearman_test) |>
  bind_rows() |>
  mutate(q_fdr = p.adjust(p, method = "BH"))

print(bag_cor, digits = 3)
write.csv(bag_cor, file.path(out_dir, "brain_age_spearman_fdr.csv"), row.names = FALSE)

##### 3) PATTERN x GROUP INTERACTION MODELS (Table S9) #####
# The interaction term is the difference in slope between SSDs and HCs. Group-specific slopes are linear combinations
# of the model coefficients (HC: score; SSD: score + interaction).
fit_interaction <- function(lv) {
  fit   <- lm(BAG_z ~ x * Group, data = mutate(df, x = as.numeric(scale(.data[[lv]]))))
  terms <- c("x", "x:GroupSSD")
  b     <- coef(fit)[terms]
  V     <- vcov(fit)[terms, terms]
  L     <- rbind(int = c(0, 1), HC = c(1, 0), SSD = c(1, 1))
  est   <- drop(L %*% b)
  se    <- sqrt(diag(L %*% V %*% t(L)))
  tcrit <- qt(0.975, fit$df.residual)
  p     <- 2 * pt(-abs(est / se), fit$df.residual)
  data.frame(
    pattern = pattern_labels[[lv]], n = nobs(fit),
    beta_int = est[["int"]], se_int = se[["int"]], t_int = est[["int"]] / se[["int"]],
    ci_low_int = est[["int"]] - tcrit * se[["int"]], ci_high_int = est[["int"]] + tcrit * se[["int"]],
    p_int = p[["int"]],
    slope_HC  = est[["HC"]],  slope_HC_ci_low  = est[["HC"]]  - tcrit * se[["HC"]],
    slope_HC_ci_high  = est[["HC"]]  + tcrit * se[["HC"]],  slope_HC_p  = p[["HC"]],
    slope_SSD = est[["SSD"]], slope_SSD_ci_low = est[["SSD"]] - tcrit * se[["SSD"]],
    slope_SSD_ci_high = est[["SSD"]] + tcrit * se[["SSD"]], slope_SSD_p = p[["SSD"]]
  )
}
bag_int <- map(lv_vars, fit_interaction) |>
  bind_rows() |>
  mutate(q_int = p.adjust(p_int, method = "BH"), .after = p_int)

print(select(bag_int, pattern, beta_int, p_int, q_int, slope_HC, slope_HC_p, slope_SSD, slope_SSD_p), digits = 3)
write.csv(bag_int, file.path(out_dir, "brain_age_group_interaction.csv"), row.names = FALSE)

##### 4) FIGURES #####
plot_data <- df |>
  select(Group, BAG_z, all_of(lv_vars)) |>
  pivot_longer(all_of(lv_vars), names_to = "lv", values_to = "score") |>
  mutate(pattern = factor(pattern_labels[lv], levels = pattern_labels))

figure_theme <- theme_minimal(base_size = 11) +
  theme(strip.text       = element_text(face = "bold", size = 12),
        axis.title       = element_text(face = "bold", size = 14),
        panel.grid.minor = element_blank(),
        legend.position  = "bottom", legend.title = element_blank())

# FDR-corrected p values (labelled "p", as in the manuscript)
p_labels <- function(pattern, q) {
  data.frame(pattern = factor(pattern, levels = pattern_labels),
             label   = ifelse(q < 0.001, "p < 0.001", sprintf("p = %.3f", q)))
}

# Figure S5: pooled sample
p_pooled <- ggplot(plot_data, aes(x = score, y = BAG_z)) +
  geom_point(color = "#4E7FB0", alpha = 0.7, size = 1.3) +
  geom_smooth(method = "lm", formula = y ~ x, color = "#E8791E", fill = "grey60", alpha = 0.4, linewidth = 0.7) +
  geom_text(data = p_labels(bag_cor$pattern, bag_cor$q_fdr), aes(label = label),
            x = Inf, y = Inf, hjust = 1.1, vjust = 2.5, size = 5.5) +
  facet_wrap(~ pattern, ncol = 2, scales = "free_x") +
  labs(x = "Latent score", y = "Brain age gap") +
  figure_theme

# Figure S6: by group; p values of the interaction terms, shown where significant
p_group <- ggplot(plot_data, aes(x = score, y = BAG_z)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 1.3) +
  geom_smooth(aes(color = Group), method = "lm", formula = y ~ x, linewidth = 0.7, fill = "grey60", alpha = 0.4) +
  geom_text(data = p_labels(bag_int$pattern, bag_int$q_int)[bag_int$q_int < 0.05, ], aes(label = label),
            x = Inf, y = Inf, hjust = 1.1, vjust = 2.5, size = 5.5) +
  scale_color_manual(values = c(HC = "#1F78B4", SSD = "#E31A1C")) +
  facet_wrap(~ pattern, ncol = 2, scales = "free_x") +
  labs(x = "Latent score", y = "Brain age gap") +
  figure_theme

ggsave(file.path(out_dir, "brain_age_scatter_wholecohort.png"), p_pooled, width = 9, height = 8,   dpi = 300, bg = "white")
ggsave(file.path(out_dir, "brain_age_scatter_by_group.png"),    p_group,  width = 9, height = 8.5, dpi = 300, bg = "white")
