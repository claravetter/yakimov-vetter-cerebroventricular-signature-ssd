# CEREBROVENTRICULAR PATTERN, TREATMENT RESISTANCE AND ILLNESS DURATION (Figure 4A and B, Tables S6 and S7) --------
# Description:  Clinical characterization of the cerebroventricular pattern in the CDP discovery cohort.
#               1) Cerebroventricular latent scores of healthy controls (HC), treatment-resistant (TRS) and
#                  non-treatment-resistant (nonTRS) patients: Welch's ANOVA with Games-Howell post hoc tests.
#               2) Illness duration of patients in the bottom vs top quartile of the cerebroventricular latent score:
#                  Welch's t-test and Cohen's d.
#
# Input:        derived/cdp_posthoc.csv
# Output:       trs_illness_duration/  TRS_WelchANOVA.csv, TRS_GamesHowell.csv, TRS_descriptives.csv     Table S6
#                                      illness_duration_WelchT.csv, illness_duration_descriptives.csv    Table S7
#                                      TRS_violin.png                                                    Figure 4A
#                                      illness_duration_violin.png                                       Figure 4B
#
# Notes:        - The sign of LV1 is arbitrary in MBSPLS. The score is multiplied by -1 so that higher scores indicate
#                 larger ventricular and choroid plexus volumes.
#               - The score is z-standardized in the full sample (n = 222), so group differences are in SD units.
#               - TRS = current or previous clozapine treatment (Clozapine_lifetime_TRS); missing in 2 patients.
#
# Author:       Yakimov, Vladislav
# Created:      2025/02/07
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(ggplot2)
library(rstatix)

out_dir <- file.path(results_dir, "trs_illness_duration")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)                       # only affects the horizontal jitter of the points in the figures

##### DATA #####
df <- read.csv(file.path(data_dir, "derived/cdp_posthoc.csv")) |>
  filter(!is.na(LV1_plexus)) |>                                     # participants with MBSPLS latent scores
  mutate(score   = -LV1_plexus,                                     # oriented (see Notes), original units
         score_z = as.numeric(scale(score)))                        # z-standardized

message("N = ", nrow(df), " participants (HC = ", sum(df$Group == "HC"), ", SSD = ", sum(df$Group == "SSD"), ")")


##### 1) CEREBROVENTRICULAR LATENT SCORES ACROSS HC, TRS AND nonTRS (Figure 4A, Table S6) #####
df_trs <- df |>
  mutate(group3 = case_when(
    Group == "HC"                                ~ "HC",
    Group == "SSD" & Clozapine_lifetime_TRS == 1 ~ "TRS",
    Group == "SSD" & Clozapine_lifetime_TRS == 0 ~ "nonTRS"
  )) |>
  filter(!is.na(group3)) |>
  mutate(group3 = factor(group3, levels = c("HC", "TRS", "nonTRS")))

group_desc <- df_trs |>
  group_by(group3) |>
  summarise(n = n(), mean_z = mean(score_z), sd_z = sd(score_z), .groups = "drop")

# Omnibus test: Welch's one-way ANOVA (no equal-variance assumption)
welch <- oneway.test(score_z ~ group3, data = df_trs, var.equal = FALSE)
welch_tbl <- data.frame(df1 = unname(welch$parameter[1]), df2 = unname(welch$parameter[2]),
                        F = unname(welch$statistic), p = welch$p.value)

# Pairwise comparisons: Games-Howell (unequal variances and group sizes; p adjusted within the test).
# rstatix reports estimate = mean(group2) - mean(group1); the contrast label follows that order.
gh_tbl <- games_howell_test(df_trs, score_z ~ group3, conf.level = 0.95) |>
  mutate(contrast = paste(group2, "-", group1)) |>
  select(contrast, mean_difference_z = estimate, conf.low, conf.high, p_games_howell = p.adj)

print(group_desc); print(welch_tbl); print(gh_tbl)
write.csv(group_desc, file.path(out_dir, "TRS_descriptives.csv"), row.names = FALSE)
write.csv(welch_tbl,  file.path(out_dir, "TRS_WelchANOVA.csv"),   row.names = FALSE)
write.csv(gh_tbl,     file.path(out_dir, "TRS_GamesHowell.csv"),  row.names = FALSE)

p_trs <- ggplot(df_trs, aes(x = group3, y = score_z, fill = group3)) +
  geom_violin(trim = FALSE, alpha = 0.6, linewidth = 0.2, colour = "black") +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.8, colour = "black") +
  geom_jitter(width = 0.08, alpha = 0.4, size = 1, colour = "black") +
  scale_fill_manual(values = c(HC = "#4DAF4A", TRS = "#E41A1C", nonTRS = "#FF7F00")) +
  labs(x = NULL, y = "Cerebroventricular Latent Score (z)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 12, face = "bold"))

ggsave(file.path(out_dir, "TRS_violin.png"), p_trs, width = 5.5, height = 4, dpi = 300, bg = "white")


##### 2) ILLNESS DURATION IN BOTTOM vs TOP QUARTILE OF THE CEREBROVENTRICULAR SCORE (Figure 4B, Table S7) #####
# Quartile cut-offs are computed among SSD participants and given in the original units of the latent score, as in
# Table S7. The z-standardized score gives the same groups.
df_ssd <- df |>
  filter(Group == "SSD") |>
  mutate(illness_duration = PSY_disease_duration_months)
cutoffs <- quantile(df_ssd$score, probs = c(0.25, 0.75))

df_quart <- df_ssd |>
  mutate(score_group = case_when(
    score <= cutoffs[1] ~ "Low scorers",
    score >= cutoffs[2] ~ "High scorers"
  )) |>
  filter(!is.na(score_group), !is.na(illness_duration)) |>
  mutate(score_group = factor(score_group, levels = c("Low scorers", "High scorers")))

duration_desc <- df_quart |>
  group_by(score_group) |>
  summarise(n = n(), mean = mean(illness_duration), sd = sd(illness_duration),
            median = median(illness_duration), iqr = IQR(illness_duration), .groups = "drop")

# Welch's two-sample t-test (High - Low) and Cohen's d with pooled SD
tt <- t.test(illness_duration ~ score_group, data = df_quart, var.equal = FALSE)
high <- df_quart$illness_duration[df_quart$score_group == "High scorers"]
low  <- df_quart$illness_duration[df_quart$score_group == "Low scorers"]
sd_pooled <- sqrt(((length(high) - 1) * var(high) + (length(low) - 1) * var(low)) /
                  (length(high) + length(low) - 2))

duration_test <- data.frame(
  cutoff_q25        = cutoffs[[1]],
  cutoff_q75        = cutoffs[[2]],
  difference_months = mean(high) - mean(low),
  ci_low            = -tt$conf.int[2],          # t.test reports Low - High; flipped to High - Low
  ci_high           = -tt$conf.int[1],
  t                 = -unname(tt$statistic),
  df                = unname(tt$parameter),
  p                 = tt$p.value,
  cohens_d          = (mean(high) - mean(low)) / sd_pooled
)

print(duration_desc); print(duration_test)
write.csv(duration_desc, file.path(out_dir, "illness_duration_descriptives.csv"), row.names = FALSE)
write.csv(duration_test, file.path(out_dir, "illness_duration_WelchT.csv"),       row.names = FALSE)

p_dur <- ggplot(df_quart, aes(x = score_group, y = illness_duration, fill = score_group)) +
  geom_violin(trim = FALSE, alpha = 0.45, linewidth = 0.3, colour = "black") +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.08, alpha = 0.8, size = 1.5) +
  scale_fill_manual(values = c("Low scorers" = "#4DAF4A", "High scorers" = "#E41A1C")) +
  labs(x = NULL, y = "Illness duration (months)") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.title.y = element_text(face = "bold"),
        axis.text    = element_text(face = "bold"))

ggsave(file.path(out_dir, "illness_duration_violin.png"), p_dur, width = 6, height = 5, dpi = 300)
