# Analysis inputs

Participant data are not distributed with the code. Point `--data-dir` to an authorized directory containing either the two cohort tables or the prepared domain tables. Retain the input column names.

## Cohort tables

The default `--input-mode=raw` expects:

- `2025-07-22_cdp_MergedData_clean_noMimicss_AncestryComp.csv`
- `2025-08-22_mimicss_MergedData_clean_AncestryComp_Thickness.csv`

The participant identifiers are `subject_id` for CDP and `subject_id_mimicss` for MIMICSS. Inputs must contain the derived MRI measurements, polygenic scores, clinical variables and ancestry components C1–C10. MRI segmentation and polygenic score calculation from genotypes are performed upstream.

The cohort tables contain 365 CDP and 131 MIMICSS records before selection. The analysis retains 222 discovery participants (128 HC, 61 SZ, 33 SZA) and 42 SZ validation participants. Before categorical encoding, the five domains contain 347 cerebral, 8 cerebroventricular, 13 global polygenic, 17 partitioned polygenic and 16 clinical features. The ten ancestry components are covariates for genetic-score correction.

Feature selection, clinical harmonization and eligibility rules are implemented in [01_prepare_data.R](../analysis/01_prepare_data.R). The method description in [docs/analysis_methods.md](../docs/analysis_methods.md) specifies the MRI/TIV transformations and filtering rules.

## Prepared domain tables

With `--input-mode=prepared`, provide fourteen CSV files: one for each of `mri`, `plexus`, `clinical`, `prs_global`, `prs_celltype`, `prs_pcs` and `aux`, using these suffixes:

| Cohort | Filename pattern |
| --- | --- |
| CDP | `<domain>_features_cleaned_ids_with_geneticsdata.csv` |
| MIMICSS | `<domain>_features_cleaned_mimics.csv` |

Tables are joined by participant identifier. Included identifiers must be unique, domain feature names must not overlap, and diagnosis labels must agree between clinical and auxiliary tables. Prepared MIMICSS sex codes are `1` for male and `2` for female; CDP labels are `m` and `f`. Missing or invalid codes and infinite numerical values are rejected.

Clinical diagnosis remains a model feature and also defines cross-validation strata. This is a multivariate association analysis rather than a diagnosis prediction task.
