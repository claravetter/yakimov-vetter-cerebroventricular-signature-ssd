# DATA PREPARATION 4: POLYGENIC SCORES, CDP AND MIMICSS ---------------------------------------------------------
# Description:  Merges the polygenic scores of a cohort into one table (one row per genotyped sample):
#               17 partitioned schizophrenia polygenic risk scores (pathway and cell type gene sets), 13 global
#               scores, and the first ten ancestry components. The scores were computed beforehand with PRS-CS and
#               PLINK (see README_posthoc.md); this script only reads the resulting .profile files (column SCORESUM).
#               The scores are adjusted for the ancestry components later, inside the MBSPLS model.
#
# Input:        raw/<cohort>/prs/partitioned/*.profile, raw/<cohort>/prs/global/*.profile
#               raw/<cohort>/prs/ancestry_mds.mds          multidimensional scaling components from PLINK
#               raw/cdp/prs/genotype_ids.csv               links genotype ID (IID) and CDP_ID
# Output:       derived/cdp_polygenic_scores.csv, derived/mimicss_polygenic_scores.csv
#
# Author:       Yakimov, Vladislav
# Created:      2025/04/15
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(purrr)
library(stringr)

dir.create(file.path(data_dir, "derived"), showWarnings = FALSE)

# Partitioned schizophrenia scores: name used in the paper = gene set in the file name (with its source)
gene_sets <- c(
  vascular             = "VascularYao2025",
  thalamus_excit_neur  = "ThalamExcitYao2025",
  microglia            = "MicrogliaYao2025",
  hippocampus_dental_gyr = "HippoDentGyrYao2025",
  hippocampus_ca1_3    = "HippoCA13Yao2025",
  hippocampus_ca4      = "HippoCA4Yao2025",
  ependymal            = "EpendymalYao2025",
  choroid_plexus       = "ChorPlexYao2025",
  astrocyte            = "AstrocyteYao2025",
  amygdala_excit_neur  = "AmygdExcitYao2025",
  oxidative_stress     = "oxidstressGOPistis22",
  neuroinflammation    = "neuroinflammGOPistis22",
  oligodendrocyte      = "OligoYao2025",
  serotonin            = "serotoninGOWarren2024",
  glutamate            = "glutamateGOWarren2024",
  gaba                 = "gabaGOWarren2024",
  dopamine             = "dopamineGOWarren2024"
)

# Global scores: trait = year of the genome-wide association study
global_traits <- c(bdnf = 2022, bip = 2024, bngf = 2016, crp = 2022, il1b = 2016, il1ra = 2016, il6 = 2016,
                   il8 = 2016, il10 = 2016, mdd = 2025, ntf3 = 2020, scz = 2022, tnfa = 2016)

read_scores <- function(cohort, file_label) {
  read_profile <- function(folder, trait, gene_set, year, score_name) {
    file <- sprintf("PRS_data-%s_phenotype-%s_pathway-%s_year-%d_ancestry-european_phi-auto.txt.profile",
                    file_label, trait, gene_set, year)
    read.table(file.path(data_dir, "raw", cohort, "prs", folder, file), header = TRUE) |>
      select(IID, all_of(setNames("SCORESUM", score_name)))
  }
  partitioned <- imap(gene_sets, \(set, name)
    read_profile("partitioned", "scz", set, 2022, paste0("prs_scz_", name)))
  global <- imap(global_traits, \(year, trait)
    read_profile("global", trait, "global", year, paste0("prs_global_", trait)))

  reduce(c(partitioned, global), full_join, by = "IID")
}

read_ancestry <- function(cohort) {
  read.table(file.path(data_dir, "raw", cohort, "prs/ancestry_mds.mds"), header = TRUE) |>
    select(IID, C1:C10)
}

# CDP: genotype ID -> participant ID; the number in the participant ID has four digits (CDPP999 -> CDPP0999)
genotype_ids <- read.csv(file.path(data_dir, "raw/cdp/prs/genotype_ids.csv")) |>
  filter(str_detect(CDP_ID, "^CDP[A-Z]\\d+$")) |>
  transmute(IID, subject_id = paste0(str_sub(CDP_ID, 1, 4), str_pad(str_sub(CDP_ID, 5), 4, pad = "0")))

prs_cdp <- read_scores("cdp", "cdp") |>
  mutate(IID = str_extract(IID, "DE.*")) |>                       # drop the family ID in front of the genotype ID
  inner_join(genotype_ids, by = "IID") |>
  left_join(read_ancestry("cdp"), by = "IID") |>
  select(subject_id, starts_with("prs_"), C1:C10)

# MIMICSS: the participant ID is part of the genotype ID ("1_MimicSS_SCZ_SP_999_T1_MimicSS" -> "SCZSP999").
# The files also contain samples of other studies, which are dropped.
prs_mimicss <- read_scores("mimicss", "mimics") |>
  filter(str_detect(IID, "MimicSS")) |>
  mutate(IID = str_remove(IID, "^\\d+_MimicSS_"),
         subject_id_mimicss = IID |> str_remove("_T\\d+_MimicSS$") |> str_remove_all("_")) |>
  left_join(read_ancestry("mimicss"), by = "IID") |>
  select(subject_id_mimicss, starts_with("prs_"), C1:C10)

stopifnot(!anyDuplicated(prs_cdp$subject_id), !anyDuplicated(prs_mimicss$subject_id_mimicss))

write.csv(prs_cdp,     file.path(data_dir, "derived/cdp_polygenic_scores.csv"),     row.names = FALSE)
write.csv(prs_mimicss, file.path(data_dir, "derived/mimicss_polygenic_scores.csv"), row.names = FALSE)
message("Polygenic scores: CDP ", nrow(prs_cdp), " samples, MIMICSS ", nrow(prs_mimicss), " samples")
