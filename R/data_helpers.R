# Shared CSV, schema and participant-join helpers.

.plexus_abort = function(...) stop(..., call. = FALSE)

.plexus_require_columns = function(x, required, label) {
  absent = setdiff(required, names(x))
  if (length(absent)) {
    .plexus_abort(label, ": missing required columns: ",
      paste(absent, collapse = ", "))
  }
  invisible(x)
}

.plexus_read_csv = function(path, label) {
  if (!file.exists(path)) .plexus_abort(label, ": file does not exist: ", path)
  header = read.csv(path, nrows = 0L, check.names = FALSE)
  if (anyDuplicated(names(header)) || anyDuplicated(make.names(names(header)))) {
    .plexus_abort(label, ": duplicate or colliding CSV column names")
  }
  x = read.csv(path, stringsAsFactors = FALSE, check.names = TRUE)
  if (!nrow(x)) .plexus_abort(label, ": empty input table")
  x
}

.plexus_check_ids = function(x, id, label, allow_duplicates = FALSE) {
  .plexus_require_columns(x, id, label)
  if (anyNA(x[[id]]) || any(!nzchar(trimws(as.character(x[[id]]))))) {
    .plexus_abort(label, ": missing or empty participant IDs")
  }
  if (!allow_duplicates && anyDuplicated(x[[id]])) {
    .plexus_abort(label, ": duplicated participant IDs in the included cohort")
  }
  invisible(x)
}

.plexus_numeric = function(x, label) {
  for (nm in names(x)) {
    if (!is.numeric(x[[nm]]) && !(is.logical(x[[nm]]) && all(is.na(x[[nm]])))) {
      .plexus_abort(label, ": non-numeric model feature: ", nm)
    }
    if (any(is.infinite(x[[nm]]))) {
      .plexus_abort(label, ": infinite values in feature: ", nm)
    }
  }
  invisible(x)
}

.plexus_csv_boundary = function(x) {
  # Apply CSV decimal precision and integer inference consistently to raw inputs
  # without writing participant data to disk or sending rows to stdout.
  csv = character()
  connection = textConnection("csv", "w", local = TRUE)
  tryCatch(write.csv(x, file = connection, row.names = FALSE),
    finally = close(connection))
  read.csv(text = paste(csv, collapse = "\n"), stringsAsFactors = FALSE, check.names = TRUE)
}

.plexus_block_files = function(cohort) {
  suffix = if (cohort == "discovery") "cleaned_ids_with_geneticsdata.csv" else "cleaned_mimics.csv"
  blocks = c("mri", "plexus", "clinical", "prs_global", "prs_celltype", "prs_pcs", "aux")
  stats::setNames(paste0(blocks, "_features_", suffix), blocks)
}

# Join the shared participant set and retain aggregate exclusion counts.
.plexus_assemble = function(tables, cohort) {
  id = if (cohort == "discovery") "subject_id" else "subject_id_mimicss"
  merge_order = c("mri", "plexus", "clinical", "prs_global", "prs_celltype", "prs_pcs")
  for (nm in names(tables)) {
    .plexus_check_ids(tables[[nm]], id, paste(cohort, nm), allow_duplicates = TRUE)
  }
  ids = tables[[merge_order[[1L]]]][[id]]
  for (nm in merge_order) ids = intersect(ids, tables[[nm]][[id]])
  if (!length(ids)) .plexus_abort(cohort, ": the input blocks have no shared participants")
  counts = list()
  for (nm in names(tables)) {
    x = tables[[nm]]
    selected = x[x[[id]] %in% ids, , drop = FALSE]
    .plexus_check_ids(selected, id, paste(cohort, nm))
    counts[[nm]] = data.frame(cohort = cohort, block = nm, input_rows = nrow(x),
      included_rows = nrow(selected), excluded_rows = nrow(x) - nrow(selected),
      excluded_duplicate_rows = sum(duplicated(x[[id]])) -
        sum(duplicated(selected[[id]])), stringsAsFactors = FALSE)
    tables[[nm]] = selected
  }
  features = character()
  for (nm in merge_order) features = c(features, setdiff(names(tables[[nm]]), id))
  if (anyDuplicated(features)) {
    .plexus_abort(cohort, ": a feature occurs in more than one data block")
  }
  merged = tables[[merge_order[[1L]]]]
  for (nm in merge_order[-1L]) merged = merge(merged, tables[[nm]], by = id, sort = TRUE)
  auxiliary = tables$aux[match(merged[[id]], tables$aux[[id]]), , drop = FALSE]
  if (anyNA(auxiliary[[id]])) .plexus_abort(cohort, ": auxiliary data are missing included participants")
  rownames(auxiliary) = NULL
  if ("MINI_dx" %in% names(auxiliary) && "MINI_dx" %in% names(merged) &&
    !identical(as.character(auxiliary$MINI_dx), as.character(merged$MINI_dx))) {
    .plexus_abort(cohort, ": clinical and auxiliary diagnosis labels disagree")
  }
  list(data = merged, auxiliary = auxiliary, counts = do.call(rbind, unname(counts)))
}
