# DATA PREPARATION 3: STRUCTURAL MRI, CDP AND MIMICSS -----------------------------------------------------------
# Description:  Merges all regional brain measures of a cohort into one table (one row per participant): volumes of
#               the ventricles, choroid plexus, cortex, subcortical regions, amygdala nuclei, hippocampal subfields,
#               thalamic nuclei and brainstem, cortical thickness, and mean curvature.
#               Both cohorts are processed with the same function. Volumes are not yet corrected for intracranial
#               volume (see 05_merge_modalities.R).
#
# Input:        raw/<cohort>/freesurfer/*.csv              FreeSurfer 7.3.2 tables, cortical measures in the
#                                                          Desikan-Killiany-Tourville (DKT) atlas
#               raw/<cohort>/choroid_plexus_gmm_volume.csv choroid plexus volumes (Gaussian mixture model)
# Output:       derived/cdp_mri.csv, derived/mimicss_mri.csv
#
# Author:       Roell, Lukas; Yakimov, Vladislav
# Created:      2025/04/17
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(purrr)
library(stringr)

dir.create(file.path(data_dir, "derived"), showWarnings = FALSE)

# Measures of the standard segmentation (aseg) that are not used: regions replaced by the more detailed
# segmentations or by the choroid plexus volumes, white matter hypointensities, vessels, and global measures
aseg_not_used <- c(
  "Left.Thalamus", "Right.Thalamus", "Left.Hippocampus", "Right.Hippocampus", "Left.Amygdala", "Right.Amygdala",
  "Brain.Stem", "Left.choroid.plexus", "Right.choroid.plexus", "Left.vessel", "Right.vessel", "CSF",
  "X5th.Ventricle", "WM.hypointensities", "Left.WM.hypointensities", "Right.WM.hypointensities",
  "non.WM.hypointensities", "Left.non.WM.hypointensities", "Right.non.WM.hypointensities",
  "BrainSegVol", "lhCortexVol", "rhCortexVol", "CortexVol", "lhCerebralWhiteMatterVol", "rhCerebralWhiteMatterVol",
  "CerebralWhiteMatterVol", "SubCortGrayVol", "TotalGrayVol", "SupraTentorialVol", "SupraTentorialVolNotVent",
  "MaskVol", "BrainSegVol.to.eTIV", "MaskVol.to.eTIV", "lhSurfaceHoles", "rhSurfaceHoles", "SurfaceHoles"
)

# Thalamic nuclei: name used in the paper = FreeSurfer abbreviation
thalamic_nuclei <- c(
  anteroventral = "AV", centrallateral = "CL", centroMedian = "CM", centralmedial = "CeM", limitans = "L.Sg",
  laterodorsal = "LD", lateralgeniculate = "LGN", lateroposterior = "LP", mediodorsal_parvocell = "MDl",
  mediodorsal_magnocell = "MDm", medialgeniculate = "MGN", reuniens = "MV.Re.", paracentral = "Pc",
  parafascicular = "Pf", paratenial = "Pt", pulvinaranterior = "PuA", pulvinarinferior = "PuI",
  pulvinarlateral = "PuL", pulvinarmedial = "PuM", ventralanterior = "VA", ventralanteriormc = "VAmc",
  ventralateral_ant = "VLa", ventralateral_post = "VLp", ventromedial = "VM", ventralposteriorlateral = "VPL",
  whole_thalamus = "Whole_thalamus"
)
thalamus_names <- c(
  setNames(paste0("Left.",  thalamic_nuclei), paste0("lh_", names(thalamic_nuclei))),
  setNames(paste0("Right.", thalamic_nuclei), paste0("rh_", names(thalamic_nuclei)))
)

merge_mri <- function(cohort) {
  read_table <- function(name) read.csv(file.path(data_dir, "raw", cohort, paste0(name, ".csv")))

  list(
    read_table("freesurfer/amygdala_nuclei_volume"),
    read_table("freesurfer/brainstem_volume") |> rename(SupCerebPedunc = SCP),
    read_table("freesurfer/hippocampal_subfields_volume"),
    read_table("freesurfer/aseg_volume") |> select(-any_of(aseg_not_used)),
    read_table("freesurfer/thalamic_nuclei_volume") |> rename(all_of(thalamus_names)),
    read_table("freesurfer/cortical_volume_lh") |> select(-eTIV),
    read_table("freesurfer/cortical_volume_rh") |> select(-eTIV),
    read_table("choroid_plexus_gmm_volume") |> select(subject_id, lh_plexus_gmm, rh_plexus_gmm),
    read_table("freesurfer/mean_curvature_lh"),
    read_table("freesurfer/mean_curvature_rh"),
    read_table("freesurfer/cortical_thickness_lh"),
    read_table("freesurfer/cortical_thickness_rh")
  ) |>
    reduce(full_join, by = "subject_id")
}

mri_cdp <- merge_mri("cdp")

# MIMICSS: the scan ID has the format of the clinical data, "SCZx0999SP" -> "SCZSP999"
mri_mimicss <- merge_mri("mimicss") |>
  mutate(subject_id_mimicss = paste0("SCZ", str_extract(subject_id, "[A-Z]{2}$"),
                                     str_pad(as.integer(str_extract(subject_id, "\\d+")), 3, pad = "0")),
         .before = 1) |>
  select(-subject_id)

write.csv(mri_cdp,     file.path(data_dir, "derived/cdp_mri.csv"),     row.names = FALSE)
write.csv(mri_mimicss, file.path(data_dir, "derived/mimicss_mri.csv"), row.names = FALSE)
message("MRI data: CDP ", nrow(mri_cdp), " scans, MIMICSS ", nrow(mri_mimicss), " scans")
