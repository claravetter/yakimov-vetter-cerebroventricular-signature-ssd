# Prepare CDP discovery and MIMICSS validation data.
# Inputs: root, data_dir, input_mode ("raw" or "prepared"), output_dir.
# Output: data, containing both cohorts, block definitions, ancestry PCs,
# auxiliary diagnosis labels, aggregate QC and the feature dictionary.
# Intermediate raw tables, block tables and cohort frames remain inspectable.

source(file.path(root, "R", "data_helpers.R"), local = TRUE)
if (length(input_mode) != 1L || !input_mode %in% c("prepared", "raw")) {
  .plexus_abort("input_mode must be 'prepared' or 'raw'")
}
if (!dir.exists(data_dir)) .plexus_abort("data_dir does not exist")
mapping = NULL
raw_qc = NULL
tables = list()

# 1. Read raw cohort files and harmonise MIMICSS variable names.
if (input_mode == "raw") {
  cdp_file = list.files(data_dir, pattern = "cdp_MergedData.*[.]csv$",
    full.names = TRUE, ignore.case = TRUE)
  mimicss_file = list.files(data_dir, pattern = "mimicss_MergedData.*[.]csv$",
    full.names = TRUE, ignore.case = TRUE)
  if (length(cdp_file) != 1L || length(mimicss_file) != 1L) {
    .plexus_abort("data_dir must contain exactly one raw CDP CSV and one raw MIMICSS CSV")
  }
  raw_discovery = .plexus_read_csv(cdp_file, "raw CDP")
  raw_validation = .plexus_read_csv(mimicss_file, "raw MIMICSS")
  rename = c(Age = "age_x", Sex = "sex", PSY_disease_duration_years = "disease_duration",
    PSY_hospitalisations = "hospitalisations", Clozapine_current = "clozapine_current",
    CPZ_aequivalent = "cpz", PANSS_pos = "panss_pos", PANSS_neg = "panss_neg",
    PANSS_gen = "panss_gen", PANSS_total = "panss_total",
    school_years_number_ = "school_years", trainingyears_number = "training_years",
    GAF = "gaf", CGI_S = "cgi", TMT_A_time_seconds_ = "tmt_a",
    TMT_B_time_seconds_ = "tmt_b", ZNS.sum.equivalent = "zns_summe",
    VLMT.equivalent = "vlmt_summeDg1_5", DSST.equivalent = "zst")
  .plexus_require_columns(raw_validation, c(unname(rename), "subject_id_mimicss"), "raw MIMICSS")
  for (nm in names(rename)) names(raw_validation)[names(raw_validation) == rename[[nm]]] = nm
  if (anyDuplicated(names(raw_validation))) .plexus_abort("raw MIMICSS: harmonised names are duplicated")
  raw_validation$PSY_disease_duration_months = raw_validation$PSY_disease_duration_years * 12
  raw_validation$TMT_BminusA_regression = raw_validation$TMT_B_time_seconds_ - raw_validation$TMT_A_time_seconds_
  raw_validation$MINI_dx = ifelse(grepl("HC", raw_validation$subject_id_mimicss, fixed = TRUE), "HC", "SZ")

  # 2. Define shared features for each modality in discovery-column order.
  raw_names = names(raw_discovery)
  plexus_features = c("lh_plexus_gmm", "rh_plexus_gmm", "X3rd.Ventricle", "X4th.Ventricle",
    "Left.Lateral.Ventricle", "Right.Lateral.Ventricle", "Left.Inf.Lat.Vent", "Right.Inf.Lat.Vent")
  clinical_features = c("Age", "Sex", "MINI_dx", "PSY_disease_duration_months", "smoker",
    "PANSS_pos", "PANSS_neg", "PANSS_gen", "PANSS_total", "IDS_C", "CGI_S", "GAF",
    "VLMT.equivalent", "DSST.equivalent", "ZNS.sum.equivalent", "TMT_BminusA_regression", "CPZ_aequivalent")
  mri_named = c("Medulla", "Midbrain", "Pons", "SupCerebPedunc", "Whole_brainstem", "Optic.Chiasm")
  .plexus_require_columns(raw_discovery, c(plexus_features, clinical_features, mri_named,
    "BrainSegVolNotVent", "EstimatedTotalIntraCranialVol", paste0("C", 1:10)), "raw CDP")
  mri_features = raw_names[grepl("(_volume|_meancurv|_thickness)$|^(Left|Right|lh_|rh_|CC_)", raw_names) |
    raw_names %in% mri_named]
  mri_features = setdiff(mri_features,
    c(plexus_features, "BrainSegVolNotVent", "Left.Inf.Lat.Vent", "Right.Inf.Lat.Vent"))
  groups = list(plexus = plexus_features, mri = mri_features,
    mri_covars = "EstimatedTotalIntraCranialVol", clinical = clinical_features,
    prs_global = raw_names[grepl("prs_global", raw_names, fixed = TRUE)],
    prs_celltype = raw_names[grepl("prs_scz", raw_names, fixed = TRUE)], prs_covars = paste0("C", 1:10))
  if (anyDuplicated(unlist(groups, use.names = FALSE))) {
    .plexus_abort("raw CDP: modality feature definitions overlap")
  }
  modality = rep(NA_character_, length(raw_names))
  for (nm in names(groups)) modality[raw_names %in% groups[[nm]]] = nm
  present = raw_names %in% names(raw_validation)
  modality[!present] = NA_character_
  mapping = data.frame(Feature = raw_names, Modality = modality,
    In_Mimics = present, In_CDP = TRUE, stringsAsFactors = FALSE)
  only_validation = setdiff(names(raw_validation), raw_names)
  if (length(only_validation)) {
    mapping = rbind(mapping, data.frame(Feature = only_validation, Modality = NA_character_,
      In_Mimics = TRUE, In_CDP = FALSE, stringsAsFactors = FALSE))
  }

  # 3. Filter participants, normalise TIV-dependent features and form blocks.
  # MRI is divided by TIV in MIMICSS only, including thickness and curvature.
  # Plexus and ventricle measures are divided by TIV in both cohorts.
  raw_counts = list()
  dropped_clinical = list()
  for (cohort in c("discovery", "validation")) {
    x = if (cohort == "discovery") raw_discovery else raw_validation
    id = if (cohort == "discovery") "subject_id" else "subject_id_mimicss"
    .plexus_check_ids(x, id, paste("raw", cohort), allow_duplicates = TRUE)
    .plexus_require_columns(x, c("PSY_disease_duration_years", "PSY_disease_duration_months",
      "CPZ_aequivalent", "MINI_dx", "Sex", "EstimatedTotalIntraCranialVol"), paste("raw", cohort))
    n_raw = nrow(x)
    duration = x$PSY_disease_duration_months
    x$PSY_disease_duration_months = ifelse(is.na(duration) & !is.na(x$PSY_disease_duration_years),
      x$PSY_disease_duration_years * 12, ifelse(is.na(duration) & x$MINI_dx == "HC", 0, duration))
    x$CPZ_aequivalent = ifelse(is.na(x$CPZ_aequivalent) & x$MINI_dx == "HC", 0, x$CPZ_aequivalent)
    x$Sex = ifelse(x$Sex == "w", "f", x$Sex)
    x = x[!is.na(x$MINI_dx) & x$MINI_dx != "BPD" & !is.na(x$Sex), , drop = FALSE]

    cohort_blocks = list()
    for (nm in c("mri", "plexus", "clinical", "prs_global", "prs_celltype", "prs_covars")) {
      features = mapping$Feature[!is.na(mapping$Modality) & mapping$Modality == nm]
      if (!length(features)) .plexus_abort(cohort, ": no shared features for block ", nm)
      cohort_blocks[[nm]] = x[, c(id, features), drop = FALSE]
    }
    tiv = x$EstimatedTotalIntraCranialVol
    if (any(!is.na(tiv) & (!is.finite(tiv) | tiv <= 0))) {
      .plexus_abort(cohort, ": TIV must be positive and finite when present")
    }
    normalised_blocks = if (cohort == "validation") c("mri", "plexus") else "plexus"
    for (nm in normalised_blocks) {
      features = setdiff(names(cohort_blocks[[nm]]), id)
      .plexus_numeric(cohort_blocks[[nm]][, features, drop = FALSE], paste(cohort, "TIV-normalised block"))
      cohort_blocks[[nm]][, features] = lapply(cohort_blocks[[nm]][, features, drop = FALSE], `/`, tiv)
    }
    mri = cohort_blocks$mri
    mri = mri[rowSums(!is.na(mri[, setdiff(names(mri), id), drop = FALSE])) > 0, , drop = FALSE]
    plexus = cohort_blocks$plexus
    plexus = plexus[plexus[[id]] %in% mri[[id]], , drop = FALSE]
    prs_global = cohort_blocks$prs_global
    prs_global = prs_global[rowSums(!is.na(prs_global[, setdiff(names(prs_global), id), drop = FALSE])) > 0,
      , drop = FALSE]
    biological_ids = intersect(mri[[id]], prs_global[[id]])
    clinical = cohort_blocks$clinical
    clinical = clinical[clinical[[id]] %in% biological_ids, , drop = FALSE]
    if (!nrow(clinical)) .plexus_abort(cohort, ": no participants after biological-block filtering")

    # Discovery features: at most 30% missing and less than 90% identical values.
    # Both cohorts: at most 30% missing per row, including ID in the denominator.
    # Discovery feature filtering is not refitted on the validation cohort.
    dropped_missing = character()
    dropped_constant = character()
    if (cohort == "discovery") {
      keep = colSums(is.na(clinical)) <= 0.3 * nrow(clinical)
      dropped_missing = names(clinical)[!keep]
      clinical = clinical[, keep, drop = FALSE]
    }
    clinical = clinical[rowSums(is.na(clinical)) <= 0.3 * ncol(clinical), , drop = FALSE]
    if (!nrow(clinical)) .plexus_abort(cohort, ": no participants after clinical missingness filtering")
    if (cohort == "discovery") {
      low_variance = logical(ncol(clinical))
      for (i in seq_along(clinical)) {
        low_variance[[i]] = max(table(clinical[[i]], useNA = "ifany")) / nrow(clinical) >= 0.9
      }
      dropped_constant = names(clinical)[low_variance]
      clinical = clinical[, !low_variance, drop = FALSE]
    }
    .plexus_require_columns(clinical, c(id, "Sex", "MINI_dx"), paste(cohort, "filtered clinical"))
    final_ids = intersect(biological_ids, clinical[[id]])
    cohort_tables = list(mri = mri, plexus = plexus, clinical = clinical,
      prs_global = prs_global, prs_celltype = cohort_blocks$prs_celltype,
      prs_pcs = cohort_blocks$prs_covars, aux = x[, c(id, "MINI_dx"), drop = FALSE])
    subset_blocks = c("prs_global", "prs_celltype", "prs_pcs", "aux")
    if (cohort == "validation") subset_blocks = c("mri", "plexus", subset_blocks)
    for (nm in subset_blocks) {
      cohort_tables[[nm]] = cohort_tables[[nm]][cohort_tables[[nm]][[id]] %in% final_ids, , drop = FALSE]
    }
    # CSV decimal precision and integer types are also used by kNN imputation.
    tables[[cohort]] = lapply(cohort_tables, .plexus_csv_boundary)
    raw_counts[[cohort]] = data.frame(cohort = cohort, raw_rows = n_raw,
      after_diagnosis_sex = nrow(x), after_biological_intersection = length(biological_ids),
      final_rows = length(final_ids))
    dropped_clinical[[cohort]] = list(missing = dropped_missing, low_variance = dropped_constant)
  }
  raw_qc = list(counts = do.call(rbind, unname(raw_counts)), dropped_clinical = dropped_clinical)
} else {
  # Prepared inputs contain the same seven CSV block tables for each cohort.
  for (cohort in c("discovery", "validation")) {
    files = .plexus_block_files(cohort)
    tables[[cohort]] = list()
    for (nm in names(files)) {
      tables[[cohort]][[nm]] = .plexus_read_csv(file.path(data_dir, files[[nm]]), paste(cohort, nm))
    }
  }
}

# 4. Join each cohort and harmonise validation clinical values.
discovery = .plexus_assemble(tables$discovery, "discovery")
validation = .plexus_assemble(tables$validation, "validation")
.plexus_require_columns(validation$data, c("Sex", "TMT_BminusA_regression"), "validation clinical")
sex = as.character(validation$data$Sex)
if (anyNA(sex) || !all(sex %in% c("1", "2"))) {
  .plexus_abort("validation: expected non-missing Sex codes 1/2")
}
validation$data$Sex = ifelse(sex == "1", "m", "f")
tmt = validation$data$TMT_BminusA_regression
validation$data$TMT_BminusA_regression = suppressWarnings(as.numeric(as.character(tmt)))
if (any(is.na(validation$data$TMT_BminusA_regression) & !is.na(tmt))) {
  .plexus_abort("validation: TMT_BminusA_regression contains non-numeric values")
}

# 5. Align model columns and check the clinical strata and numeric features.
block_order = c("mri", "plexus", "prs_global", "prs_celltype", "clinical")
blocks = list()
for (nm in block_order) blocks[[nm]] = setdiff(names(tables$discovery[[nm]]), "subject_id")
covariates = setdiff(names(tables$discovery$prs_pcs), "subject_id")
feature_columns = c(unlist(blocks, use.names = FALSE), covariates)
for (nm in block_order) {
  if (!length(blocks[[nm]])) .plexus_abort("discovery: empty feature block ", nm)
  .plexus_require_columns(validation$data, blocks[[nm]], paste("validation", nm))
}
.plexus_require_columns(validation$data, covariates, "validation ancestry PCs")
.plexus_require_columns(discovery$data, c("Sex", "MINI_dx"), "discovery clinical")
if (anyNA(discovery$data$Sex) || !all(discovery$data$Sex %in% c("m", "f"))) {
  .plexus_abort("discovery: expected non-missing Sex labels m/f")
}
if (anyNA(discovery$data$MINI_dx) || anyNA(validation$data$MINI_dx)) {
  .plexus_abort("Clinical diagnosis/stratum must not be missing")
}
if (!all(validation$data$MINI_dx %in% unique(discovery$data$MINI_dx))) {
  .plexus_abort("validation: diagnosis labels unseen in discovery")
}
numeric_columns = setdiff(feature_columns, c("Sex", "MINI_dx"))
.plexus_numeric(discovery$data[, numeric_columns, drop = FALSE], "discovery")
.plexus_numeric(validation$data[, numeric_columns, drop = FALSE], "validation")
discovery$data = discovery$data[, c("subject_id", feature_columns), drop = FALSE]
validation$data = validation$data[, c("subject_id_mimicss", feature_columns), drop = FALSE]

# 6. Collect model inputs and write aggregate preprocessing summaries.
diagnosis_counts = list()
for (cohort in c("discovery", "validation")) {
  cohort_data = if (cohort == "discovery") discovery$data else validation$data
  counts = as.data.frame(table(cohort_data$MINI_dx), stringsAsFactors = FALSE)
  names(counts) = c("diagnosis", "n")
  diagnosis_counts[[cohort]] = data.frame(cohort = cohort, counts, stringsAsFactors = FALSE)
}
notes = c("MRI divided by TIV only in MIMICSS; plexus divided by TIV in both cohorts.",
  "MIMICSS TMT is B minus A; CDP TMT is the supplied regression measure.",
  "CDP clinical filtering uses all discovery participants before cross-validation.",
  "The clinical row-missingness denominator includes the ID column.",
  "Unused CDP MRI/plexus rows are removed by the final inner join; final IDs must be unique.",
  "MIMICSS Sex codes must be non-missing and equal to 1 (male) or 2 (female).",
  "ECT is not used as a feature or an exclusion criterion.",
  "Raw mode applies CSV serialisation and parsing, including integer inference and decimal text precision.",
  "No sample-derived transformations are fitted here beyond the clinical feature filters.")
qc = list(mode = input_mode, block_counts = rbind(discovery$counts, validation$counts),
  diagnosis_counts = do.call(rbind, unname(diagnosis_counts)), raw = raw_qc, notes = notes)
if (is.null(mapping)) {
  mapping = data.frame(Feature = feature_columns,
    Modality = c(rep(names(blocks), lengths(blocks)), rep("prs_covars", length(covariates))),
    In_Mimics = TRUE, In_CDP = TRUE, stringsAsFactors = FALSE)
}
data = list(discovery = discovery$data, validation = validation$data, blocks = blocks,
  covariates = covariates, auxiliary = list(discovery = discovery$auxiliary, validation = validation$auxiliary),
  qc = qc, feature_mapping = mapping)
if (exists("config") && identical(config$profile, "full")) {
  if (nrow(data$discovery) != config$expected_discovery_n ||
    nrow(data$validation) != config$expected_validation_n) {
    .plexus_abort("Full analysis requires 222 discovery and 42 validation participants.")
  }
  expected = c(mri = 347L, plexus = 8L, prs_global = 13L, prs_celltype = 17L, clinical = 16L)
  if (!identical(lengths(data$blocks)[names(expected)], expected) || length(data$covariates) != 10L) {
    .plexus_abort("Unexpected block schema for the full analysis.")
  }
  dx = table(factor(data$discovery$MINI_dx, levels = c("HC", "SZ", "SZA")))
  if (!identical(as.integer(dx), c(128L, 61L, 33L)) || any(data$validation$MINI_dx != "SZ")) {
    .plexus_abort("Unexpected diagnostic group counts for the full analysis.")
  }
}
if (!is.null(output_dir)) {
  preprocessing_dir = file.path(output_dir, "preprocessing")
  if (!dir.exists(preprocessing_dir) && !dir.create(preprocessing_dir, recursive = TRUE)) {
    .plexus_abort("Cannot create preprocessing output directory")
  }
  write.csv(qc$block_counts, file.path(preprocessing_dir, "preprocessing_block_counts.csv"), row.names = FALSE)
  write.csv(qc$diagnosis_counts, file.path(preprocessing_dir, "preprocessing_diagnosis_counts.csv"), row.names = FALSE)
  write.csv(mapping, file.path(preprocessing_dir, "feature_modality_mapping.csv"), row.names = FALSE)
  if (!is.null(raw_qc)) {
    write.csv(raw_qc$counts, file.path(preprocessing_dir, "raw_preprocessing_counts.csv"), row.names = FALSE)
  }
  writeLines(notes, file.path(preprocessing_dir, "preprocessing_notes.txt"))
}
invisible(data)
