#!/usr/bin/env Rscript
# Rscript tests/test_preprocess.R
# Synthetic preprocessing, schema and participant-ID checks.
this_script = sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1L])
repo_root = if (!is.na(this_script)) dirname(dirname(normalizePath(this_script))) else getwd()
source(file.path(repo_root, "R", "data_helpers.R"))

# Each run sources the sequential stage in its own analysis workspace.
prepare_data = function(data_dir, output_dir = NULL) {
  analysis = new.env(parent = globalenv())
  analysis$root = repo_root
  analysis$data_dir = data_dir
  analysis$output_dir = output_dir
  analysis$input_mode = "prepared"
  sys.source(file.path(repo_root, "analysis", "01_prepare_data.R"), envir = analysis)
  analysis$data
}

expect_error = function(expr, pattern) {
  caught = tryCatch({
    force(expr)
    NULL
  }, error = function(e) conditionMessage(e))
  if (is.null(caught) || !grepl(pattern, caught, fixed = TRUE)) {
    stop("Expected validation error containing: ", pattern, call. = FALSE)
  }
  invisible(TRUE)
}

synthetic_tables = function(cohort) {
  id_name = if (cohort == "discovery") "subject_id" else "subject_id_mimicss"
  ids = paste0(if (cohort == "discovery") "example_d_" else "example_v_", c(3, 1, 4, 2))
  id_frame = stats::setNames(data.frame(ids, stringsAsFactors = FALSE), id_name)
  add = function(...) cbind(id_frame, data.frame(..., stringsAsFactors = FALSE))
  list(mri = add(cortex_volume = c(2, 5, 4, 8)),
    plexus = add(lh_plexus_gmm = c(.1, .2, .15, .3)),
    clinical = add(Age = c(20, 30, 40, 50),
      Sex = if (cohort == "discovery") c("m", "f", "m", "f") else c(1, 2, 1, 2),
      MINI_dx = c("SZ", "HC", "SZ", "HC"),
      TMT_BminusA_regression = c(10, 20, NA, 40)),
    prs_global = add(prs_global_scz = c(.2, .1, .4, .3)),
    prs_celltype = add(prs_scz_cell = c(.4, .7, .3, .6)),
    prs_pcs = add(C1 = c(-.1, .2, .3, -.4)),
    aux = add(MINI_dx = c("SZ", "HC", "SZ", "HC")))
}

scratch = tempfile("plexus_preprocess_test_")
dir.create(scratch)
# CSV storage types control integer rounding inside kNN imputation.
stored = .plexus_csv_boundary(data.frame(duration = c(12, 24),
  normalised_measure = c(1 / 3, 2 / 3), diagnosis = c("HC", "SZ")))
stopifnot(identical(stored$duration, c(12L, 24L)),
  identical(stored$normalised_measure, c(0.333333333333333, 0.666666666666667)),
  identical(stored$diagnosis, c("HC", "SZ")))
write_tables = function(tables, cohort) {
  filenames = .plexus_block_files(cohort)
  for (nm in names(tables)) {
    write.csv(tables[[nm]], file.path(scratch, filenames[[nm]]), row.names = FALSE)
  }
}
discovery = synthetic_tables("discovery")
validation = synthetic_tables("validation")
write_tables(discovery, "discovery")
write_tables(validation, "validation")
baseline = prepare_data(scratch)
stopifnot(nrow(baseline$discovery) == 4L, nrow(baseline$validation) == 4L,
  identical(names(baseline$blocks), c("mri", "plexus", "prs_global", "prs_celltype", "clinical")),
  identical(baseline$discovery$subject_id, sort(discovery$mri$subject_id)),
  identical(sort(unique(baseline$validation$Sex)), c("f", "m")),
  identical(baseline$auxiliary$discovery$subject_id, baseline$discovery$subject_id),
  identical(baseline$covariates, "C1"))
# A duplicated included ID must never inflate the cohort through a join.
duplicate = discovery
duplicate$mri = rbind(duplicate$mri, duplicate$mri[1L, ])
write_tables(duplicate, "discovery")
expect_error(prepare_data(scratch), "duplicated participant IDs")
# Unused MRI rows may be duplicated if absent from the final cohort.
unused = discovery
extra = unused$mri[c(1L, 1L), ]
extra$subject_id = "example_excluded"
unused$mri = rbind(unused$mri, extra)
write_tables(unused, "discovery")
with_unused = prepare_data(scratch)
stopifnot(identical(baseline$discovery, with_unused$discovery),
  sum(with_unused$qc$block_counts$excluded_duplicate_rows) == 1L)
write_tables(discovery, "discovery")
# A novel/invalid sex code must not silently become female.
bad_sex = validation
bad_sex$clinical$Sex[1L] = 9L
write_tables(bad_sex, "validation")
expect_error(prepare_data(scratch), "expected non-missing Sex codes 1/2")
bad_sex$clinical$Sex[1L] = NA_integer_
write_tables(bad_sex, "validation")
expect_error(prepare_data(scratch), "expected non-missing Sex codes 1/2")
write_tables(validation, "validation")
bad_schema = validation
names(bad_schema$mri)[2L] = "wrong_cortex_feature"
write_tables(bad_schema, "validation")
expect_error(prepare_data(scratch), "missing required columns")
write_tables(validation, "validation")
bad_numeric = validation
bad_numeric$clinical$TMT_BminusA_regression = c("invalid", "20", NA, "40")
write_tables(bad_numeric, "validation")
expect_error(prepare_data(scratch), "contains non-numeric values")
write_tables(validation, "validation")
bad_aux = discovery
bad_aux$aux$MINI_dx[1L] = "HC"
write_tables(bad_aux, "discovery")
expect_error(prepare_data(scratch), "diagnosis labels disagree")
write_tables(discovery, "discovery")
overlapping = discovery
names(overlapping$prs_global)[2L] = "cortex_volume"
write_tables(overlapping, "discovery")
expect_error(prepare_data(scratch), "feature occurs in more than one data block")
write_tables(discovery, "discovery")
output = file.path(scratch, "qc")
invisible(prepare_data(scratch, output_dir = output))
output_text = unlist(lapply(list.files(file.path(output, "preprocessing"), full.names = TRUE), readLines, warn = FALSE))
stopifnot(!any(grepl("example_[dv]_", output_text)))
cat("PASS: synthetic preprocessing validation, ordering, schema and ID-free QC checks\n")
unlink(scratch, recursive = TRUE)
