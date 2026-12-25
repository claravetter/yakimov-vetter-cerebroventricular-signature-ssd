# Data preparation and post hoc analyses

This part of the repository contains the steps before and after the multiblock sparse partial least squares (MBSPLS) analysis described in [README.md](README.md): the preparation of the clinical, MRI and genetic data of both cohorts, and all analyses based on the latent scores of the cerebroventricular signature (LV1).

## Order of the analysis

1. **`run_data_preparation.R`** runs `data_preparation/01` to `05` and creates the two merged data sets `cdp_MergedData.csv` (discovery cohort) and `mimicss_MergedData.csv` (validation cohort).
2. **`run_analysis.R`** runs the MBSPLS analysis on these two files (`analysis/01` to `05`, see [README.md](README.md)) and provides the latent scores and feature weights.
3. **`run_posthoc.R`** runs `analysis/06` to `14` and creates the tables and figures listed below.

Each script can also be run on its own, in the order of the numbers.

## Scripts

| Script | What it does | Result in the paper |
| --- | --- | --- |
| `data_preparation/01_clinical_cdp.R` | Clinical data CDP: adds cognitive scores, excludes participants who are also in MIMICSS | |
| `data_preparation/02_clinical_mimicss.R` | Clinical data MIMICSS: selects and renames variables, removes relatives | |
| `data_preparation/03_mri.R` | Merges all FreeSurfer tables and the choroid plexus volumes, both cohorts | |
| `data_preparation/04_polygenic_scores.R` | Merges 17 partitioned and 13 global polygenic scores and the ancestry components, both cohorts | |
| `data_preparation/05_merge_modalities.R` | Merges the three modalities, corrects brain volumes for intracranial volume | |
| `analysis/06_add_latent_scores.R` | Adds the LV1 latent scores and plasma proteins to the merged data | |
| `analysis/07_sample_characteristics.R` | Sample characteristics and group comparisons | Table 1, Table S2 |
| `analysis/08_sem_discovery.R` | Structural equation models in CDP: primary model M0, alternative models M1 to M4 | Figure 3B, Figure S3B, Tables S5.1 to S5.3 |
| `analysis/09_sem_path_diagrams.R` | Path diagrams of M0 to M4 | Figure 3A, Figure S4 |
| `analysis/10_sem_validation.R` | Multi-group model CDP and MIMICSS, Wald test of equal paths | Figure S3C |
| `analysis/11_brain_age_gap.R` | Signature patterns and brain age gap | Tables S8 and S9, Figures S5 and S6 |
| `analysis/12_trs_illness_duration.R` | Cerebroventricular pattern, treatment resistance and illness duration | Figure 4A and B, Tables S6 and S7 |
| `analysis/13_plasma_proteins.R` | Signature patterns and plasma proteins | Figure 4C and D, Tables S10 and S11, Figures S7 and S8 |
| `analysis/14_partitioned_prs_overlap.R` | Overlap of the partitioned scores with the global schizophrenia score | Supplementary Results |

Figure 2, Figure S2 and Table S4 come from the MBSPLS analysis. Figure 1 and Figure S1 are schematic drawings. Icons, titles and brackets in the published figures were added in BioRender.

## How to run

1. Install R 4.5.1 and the packages. The exact versions are in `config/posthoc_renv.lock`. This installs them into a separate folder, without changing other R libraries:

   ```r
   install.packages("renv")
   renv::restore(lockfile = "config/posthoc_renv.lock", library = ".local/library_posthoc")
   ```

   Older package versions are compiled from source, which needs the same C++ and Fortran tools as the MBSPLS analysis (see README.md). Newer versions give the same results (tested with R 4.5.3, dplyr 1.2.1, ggplot2 4.0.3), with one exception: lavaan must be version 0.6-20 (`remotes::install_version("lavaan", "0.6-20")`), because later versions calculate the bootstrap standard errors of the standardized estimates differently.

2. Set the folders in `config/posthoc_settings.R`. `data_dir` must contain the input files listed below, `mbspls_dir` the results of the MBSPLS analysis.
3. Open R in the repository folder and run:

   ```r
   source("run_data_preparation.R")   # a few seconds
   # MBSPLS analysis, see README.md
   source("run_posthoc.R")            # about 3 minutes
   ```

Main packages: lavaan 0.6-20, dplyr 1.1.4, tidyr 1.3.1, purrr 1.1.0, stringr 1.5.2, ggplot2 4.0.2, patchwork 1.3.2, rstatix 1.1.0, readxl 1.6.0; only for the path diagrams: DiagrammeR 1.0.12, DiagrammeRsvg 0.1, rsvg 2.6.1, png 0.1-9, gridExtra 2.3.1.

## Input files

Individual-level data are not part of the repository (see the data availability statement of the paper). `<cohort>` is `cdp` or `mimicss`; all files are in `data_dir`.

| File | Content |
| --- | --- |
| `raw/cdp/clinical.csv` | Clinical and demographic data CDP |
| `raw/cdp/cognition_imputed.csv` | Cognitive scores CDP; missing TMT B-A values imputed by regression |
| `raw/mimicss/clinical.xlsx` | Clinical, demographic and cognitive data MIMICSS |
| `raw/participants_in_both_cohorts.csv` | IDs of people who took part in both studies |
| `raw/<cohort>/freesurfer/*.csv` | FreeSurfer tables: `aseg_volume`, `amygdala_nuclei_volume`, `hippocampal_subfields_volume`, `thalamic_nuclei_volume`, `brainstem_volume`, and `cortical_volume`, `cortical_thickness`, `mean_curvature` for `lh` and `rh` |
| `raw/<cohort>/choroid_plexus_gmm_volume.csv` | Choroid plexus volumes, left and right |
| `raw/<cohort>/prs/partitioned/*.profile`, `raw/<cohort>/prs/global/*.profile` | Polygenic scores (PLINK output, one file per score) |
| `raw/<cohort>/prs/ancestry_mds.mds` | Ancestry components (PLINK output) |
| `raw/cdp/prs/genotype_ids.csv` | Link between genotype ID and CDP ID |
| `raw/cdp/plasma_proteins.csv` | Plasma protein concentrations; values below the lower limit of detection set to half the limit |
| `raw/cdp/brain_age.csv` | brainageR output |

From the MBSPLS analysis (folder `model/seed_010` of a run, in `mbspls_dir`):

| File | Content |
| --- | --- |
| `scores_train_010.csv`, `scores_val_010.csv` | Latent scores of the discovery and the validation cohort |
| `row_identity_private.rds` | Participant IDs in the row order of the score files |
| `bootstrap_ci_table_010.csv` | Bootstrap mean weights (Table S4) |

**Latent scores.** The post hoc analyses in the paper use the features selected in at least 50% of the bootstrap resamples, weighted with their bootstrap mean weights (Table S4). In mlr3mbspls 0.2.7 this corresponds to `stable_weight_source = "bootstrap_mean"`. The default setting (`"training"`) gives almost identical scores (r ≥ 0.99), but p values of the post hoc analyses can differ slightly from the paper. `score_mode` in `config/posthoc_settings.R` sets which model variant (column `mode` of the score files) is used.

## Steps that are not part of this repository

These steps ran beforehand with published tools; details and references are in the Supplementary Methods.

- **MRI:** FreeSurfer 7.3.2 (DKT atlas, amygdala nuclei, hippocampal subfields, thalamic nuclei, brainstem); choroid plexus segmentation with a Gaussian mixture model; brain age with brainageR 2.1.
- **Genotyping:** quality control with PLINK, imputation on the Michigan Imputation Server.
- **Polygenic scores:** PRS-CS (auto setting, European 1000 Genomes reference panel) and PLINK `--score`. The partitioned scores use only variants within ±10 kb of the genes of a gene set.
- **Ancestry components:** PLINK 1.9, separately for each cohort, on pruned genotyped variants: `plink --bfile <genotypes> --extract <pruned variants> --keep <participants> --cluster --mds-plot 20 eigendecomp`.

## Expected results

Values from the paper to check a new run:

| Script | Result |
| --- | --- |
| `05` | CDP 364 participants, MIMICSS 131 participants in the merged files |
| `06` | 222 CDP (94 SSDs, 128 HCs) and 42 MIMICSS participants with latent scores |
| `08` | M0: genetic → clinical β = 0.237, genetic → cerebral β = 0.121, cerebroventricular → clinical β = 0.182, cerebral → clinical β = 0.246; M2 vs M0: χ²(1) = 0.02, p = 0.892 |
| `10` | Wald test: χ²(5) = 1.67, p = 0.893 |
| `11` | n = 217; cerebroventricular pattern ρ = 0.23, FDR-corrected p = 0.003 |
| `12` | Welch's ANOVA F(2, 77.05) = 3.60, p = 0.032; illness duration 72.24 months longer in the top quartile, p = 0.049 |
| `13` | n = 122; NT-3 and cerebral pattern ρ = -0.34, FDR-corrected p = 0.002; hsCRP × group β = 0.80 |
| `14` | Overlap r = 0.23 to 0.54; Spearman ρ = 0.79 |

The bootstrap of the structural equation models uses fixed seeds. The confidence intervals in the published Figure S3C come from a run without a fixed seed and differ from the output of script `10` by less than 0.01.
