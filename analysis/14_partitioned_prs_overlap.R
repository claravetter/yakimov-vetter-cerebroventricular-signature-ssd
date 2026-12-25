# PARTITIONED AND GLOBAL SCHIZOPHRENIA POLYGENIC RISK SCORES (Supplementary Results) -----------------------------
# Description:  Tests whether the weights of the 17 partitioned schizophrenia polygenic risk scores (PRSs) in the
#               cerebroventricular signature follow their overlap with the global schizophrenia PRS.
#               1) Correlation of each partitioned PRS with the global schizophrenia PRS, and median correlation
#                  among the partitioned PRSs (discovery sample, n = 222).
#               2) Spearman correlation between this overlap and the absolute LV1 weights (Table S4), n = 17 scores.
#
# Input:        derived/cdp_posthoc.csv
#               bootstrap_ci_table_010.csv (in mbspls_dir)   bootstrap mean weights of the MBSPLS analysis
# Output:       partitioned_prs/partitioned_prs_overlap.csv
#
# Author:       Yakimov, Vladislav
# Created:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)

out_dir <- file.path(results_dir, "partitioned_prs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df <- read.csv(file.path(data_dir, "derived/cdp_posthoc.csv")) |>
  filter(!is.na(LV1_plexus))
weights <- read.csv(file.path(mbspls_dir, "bootstrap_ci_table_010.csv")) |>
  filter(component == "LC_01", block == "prs_celltype")

partitioned <- select(df, starts_with("prs_scz_"))

# 1) Overlap with the global schizophrenia PRS and among the partitioned PRSs
overlap <- data.frame(score        = names(partitioned),
                      r_global_prs = as.numeric(cor(partitioned, df$prs_global_scz))) |>
  left_join(transmute(weights, score = feature, abs_weight_LV1 = abs(boot_mean)), by = "score") |>
  arrange(desc(abs_weight_LV1))

r_among <- cor(partitioned)
message("Correlation with the global PRS: r = ", paste(sprintf("%.2f", range(overlap$r_global_prs)), collapse = " to "))
message("Median correlation among the partitioned PRSs: r = ", sprintf("%.2f", median(r_among[upper.tri(r_among)])))

# 2) Overlap vs weight
test <- cor.test(overlap$r_global_prs, overlap$abs_weight_LV1, method = "spearman")
message(sprintf("Overlap vs absolute LV1 weight: Spearman rho = %.2f, p = %.2g, n = %d", test$estimate, test$p.value, nrow(overlap)))

print(overlap, digits = 2)
write.csv(overlap, file.path(out_dir, "partitioned_prs_overlap.csv"), row.names = FALSE)
