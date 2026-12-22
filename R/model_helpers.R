# Small helpers for repeated table exports, storage alignment and model plots.

align_numeric_task = function(task, training_col_info, stage) {
  reference = as.data.frame(training_col_info)
  actual = as.data.frame(task$col_info)
  features = task$feature_names
  target = reference$type[match(features, reference$id)]
  current = actual$type[match(features, actual$id)]
  if (anyNA(target) || anyNA(current)) stop("Task features differ from the training prototype.")
  changed = features[target != current]
  alignment = data.frame(stage = rep(stage, length(changed)), feature = changed,
    training_type = target[target != current], validation_type_before = current[target != current],
    validation_type_after = target[target != current], stringsAsFactors = FALSE)
  if (!length(changed)) {
    return(list(task = task, alignment = alignment))
  }
  aligned = task$clone(deep = TRUE)
  for (i in seq_len(nrow(alignment))) {
    column = alignment$feature[i]
    types = c(alignment$validation_type_before[i], alignment$training_type[i])
    if (!setequal(types, c("integer", "numeric"))) {
      stop("Only lossless integer/numeric storage alignment is supported: ", column)
    }
    before = task$data(cols = column)[[1L]]
    if (alignment$training_type[i] == "integer") {
      finite = before[!is.na(before)]
      if (any(!is.finite(finite)) || any(finite != trunc(finite)) ||
        any(abs(finite) > .Machine$integer.max)) {
        stop("Validation values cannot be represented as training integers without loss: ", column)
      }
      after = as.integer(before)
    } else {
      after = as.double(before)
    }
    if (!identical(is.na(before), is.na(after)) ||
      !all(before[!is.na(before)] == after[!is.na(after)])) {
      stop("Numeric storage alignment changed values: ", column)
    }
    aligned$cbind(data.table::as.data.table(stats::setNames(list(after), column)))
  }
  list(task = aligned, alignment = alignment)
}

weights_table = function(weights, seed, mode, threshold = NA_real_) {
  rows = list()
  for (k in seq_along(weights)) {
    for (block in names(weights[[k]])) {
      w = weights[[k]][[block]]
      if (!length(w)) next
      rows[[length(rows) + 1L]] = data.table::data.table(seed = seed, mode = mode,
        freq_threshold = threshold, component = sprintf("LC_%02d", k), block = block,
        feature = if (is.null(names(w))) paste0(block, ":", seq_along(w)) else names(w), weight = as.numeric(w))
    }
  }
  if (!length(rows)) {
    return(data.table::data.table(seed = integer(), mode = character(),
      freq_threshold = numeric(), component = character(), block = character(),
      feature = character(), weight = numeric()))
  }
  data.table::rbindlist(rows)
}

scores_table = function(scores, seed, mode, cohort, threshold = NA_real_) {
  if (is.null(scores)) scores = matrix(numeric(), 0L, 0L)
  out = data.table::as.data.table(scores)
  if (!nrow(out)) {
    return(data.table::data.table(seed = integer(), mode = character(),
      set = character(), freq_threshold = numeric(), row_id = integer()))
  }
  out[, `:=`(seed = seed, mode = mode, set = cohort, freq_threshold = threshold, row_id = seq_len(.N))]
  data.table::setcolorder(out, c("seed", "mode", "set", "freq_threshold", "row_id",
    setdiff(names(out), c("seed", "mode", "set", "freq_threshold", "row_id"))))
  out
}

validation_table = function(payload, seed, mode, threshold = NA_real_) {
  mac = payload$mac_comp
  if (is.null(mac) || !length(mac) || any(!is.finite(mac))) stop("Validation payload has no finite MAC values.")
  component = if (is.null(names(mac))) paste0("LC", seq_along(mac)) else names(mac)
  out = data.table::data.table(seed = seed, mode = mode, freq_threshold = threshold,
    component = component, objective = as.numeric(mac))
  fields = c(val_test_p = "p_value", val_test_stat = "test_stat")
  for (field in names(fields)) {
    value = payload[[field]]
    if (is.null(value)) next
    if (!is.null(names(value))) value = value[component]
    data.table::set(out, j = fields[[field]], value = as.numeric(value))
  }
  if (!is.null(payload$perf_metric)) out[, metric := as.character(payload$perf_metric)]
  out
}

save_model_plots = function(learner, seed, mode, selection, k, path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  weight_source = if (selection == "none") "weights" else "bootstrap"
  specs = list(
    weights = list(type = "mbspls_weights", source = weight_source, alpha_by_stability = TRUE),
    variance = list(type = "mbspls_variance", source = weight_source, layout = "grouped", show_total = TRUE),
    scree = list(type = "mbspls_scree", source = weight_source, cumulative = FALSE),
    scree_cumulative = list(type = "mbspls_scree", source = weight_source, cumulative = TRUE),
    heatmap_lv = list(type = "mbspls_heatmap", source = weight_source, compare = "lv", absolute = FALSE, method = "spearman"),
    heatmap_lc = list(type = "mbspls_heatmap", source = weight_source, compare = "lc", absolute = FALSE, method = "spearman"),
    network_lv = list(type = "mbspls_network", source = weight_source, compare = "lv", cutoff = 0.30, absolute = FALSE, method = "spearman"),
    network_lc = list(type = "mbspls_network", source = weight_source, compare = "lc", cutoff = 0.30, absolute = FALSE, method = "spearman"))
  for (kk in seq_len(k)) {
    specs[[sprintf("scores_LC%02d", kk)]] = list(type = "mbspls_scores",
      source = weight_source, component = kk, standardize = TRUE, density = "none", annotate = TRUE)
  }
  rows = list()
  for (name in names(specs)) {
    file = file.path(path, sprintf("%03d_%s_%s.pdf", seed, mode, name))
    warnings = character()
    status = tryCatch(withCallingHandlers({
      plot = do.call(ggplot2::autoplot, c(list(object = learner), specs[[name]]))
      ggplot2::ggsave(file, plot = plot,
        width = if (name == "weights") 25 else 16, height = if (name == "weights") 30 else 12,
        dpi = 200, limitsize = FALSE)
      "ok"
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      diagnostic = conditionMessage(e)
      if (startsWith(name, "network_") && grepl("No pairs exceed cutoff", diagnostic, fixed = TRUE)) {
        # An empty graph is a valid display result, not an analysis failure.
        # The plotting method throws for an empty network; retain its diagnostic and
        # render an explicit empty-network panel without inventing edges.
        warnings <<- c(warnings, paste("Empty network:", diagnostic))
        panel = ggplot2::ggplot() + ggplot2::theme_void() +
          ggplot2::annotate("text", x = 0, y = 0,
            label = "No pairs exceed the displayed |Spearman correlation| cutoff of 0.30.", size = 5) +
          ggplot2::labs(title = paste(mode, name))
        ggplot2::ggsave(file, plot = panel, width = 16, height = 12, limitsize = FALSE)
        "ok"
      } else {
        paste0("error: ", diagnostic)
      }
    }
    )
    rows[[name]] = data.table::data.table(mode = mode, plot = name, file = basename(file),
      status = status, warnings = paste(unique(warnings), collapse = " | "))
  }
  data.table::rbindlist(rows)
}
