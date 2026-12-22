# Summarize bootstrap means and score coefficients, and plot selected features.
# Run after 03_final_model.R; final_dir contains the fitted model tables.

source(file.path(root, "R", "plot_bootstrap_means.R"), local = TRUE)
final_dir = normalizePath(final_dir, mustWork = TRUE)

# Read the four summary tables written by the final-model stage.
table_paths = list()
for (prefix in c("bootstrap_ci_table", "bootstrap_freq_table", "weights", "validation")) {
  paths = list.files(final_dir, pattern = paste0("^", prefix, "_[0-9]+[.]csv$"),
    full.names = TRUE)
  if (length(paths) != 1L) stop("Expected exactly one computed ", prefix, " table.")
  table_paths[[prefix]] = paths
}
ci = utils::read.csv(table_paths$bootstrap_ci_table, check.names = FALSE, stringsAsFactors = FALSE)
freq = utils::read.csv(table_paths$bootstrap_freq_table, check.names = FALSE, stringsAsFactors = FALSE)
weights = utils::read.csv(table_paths$weights, check.names = FALSE, stringsAsFactors = FALSE)
validation = utils::read.csv(table_paths$validation, check.names = FALSE, stringsAsFactors = FALSE)

keys = c("component", "block", "feature")
required_columns = list(
  ci = c(keys, "boot_mean", "ci_lower", "ci_upper"),
  freq = c(keys, "freq"),
  weights = c(keys, "mode", "weight")
)
tables = list(ci = ci, freq = freq, weights = weights)
for (table_name in names(tables)) {
  missing_columns = setdiff(required_columns[[table_name]], names(tables[[table_name]]))
  if (length(missing_columns)) {
    stop(table_name, ": missing columns ", paste(missing_columns, collapse = ", "))
  }
}
ci_keys = do.call(paste, c(ci[keys], sep = "\r"))
freq_keys = do.call(paste, c(freq[keys], sep = "\r"))
if (anyDuplicated(ci_keys) || anyDuplicated(freq_keys) || !setequal(ci_keys, freq_keys)) {
  stop("Bootstrap tables have inconsistent feature keys.")
}
for (values in c(ci[c("boot_mean", "ci_lower", "ci_upper")], freq["freq"])) {
  if (!is.numeric(values) || any(!is.finite(values))) stop("Invalid bootstrap summary values.")
}
if (any(freq$freq < 0 | freq$freq > 1) || any(ci$ci_lower > ci$ci_upper)) {
  stop("Invalid bootstrap summary values.")
}

# Combine bootstrap estimates with their selection frequencies.
combined = merge(ci, freq, by = keys, sort = FALSE)
block_labels = c(clinical = "Clinical phenotype", plexus = "Cerebroventricular morphology",
  prs_global = "Global genetic scores", prs_celltype = "Partitioned genetic scores",
  mri = "Cerebral morphology")
if (any(!combined$block %in% names(block_labels)) ||
  any(!grepl("^LC_[0-9]+$", combined$component))) {
  stop("Unexpected model block or component labels.")
}
if (anyNA(combined[keys]) || any(!nzchar(combined$feature))) stop("Missing model feature labels.")
combined = combined[order(combined$component,
  match(combined$block, names(block_labels)), -combined$freq, combined$feature), ]
rownames(combined) = NULL

# Reverse LC1 for presentation, including the interval endpoints.
oriented = combined[, c(keys, "freq", "boot_mean", "ci_lower", "ci_upper")]
flip = oriented$component == "LC_01"
old_lower = oriented$ci_lower[flip]
oriented$boot_mean[flip] = -oriented$boot_mean[flip]
oriented$ci_lower[flip] = -oriented$ci_upper[flip]
oriented$ci_upper[flip] = -old_lower
selected = oriented[oriented$freq >= 0.5, , drop = FALSE]
strict_selected = oriented[oriented$freq > 0.5, , drop = FALSE]
summary_dir = file.path(final_dir, "summary")
plot_dir = file.path(summary_dir, "bootstrap_mean_plots")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
if (config$plots) dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(selected, file.path(summary_dir, "bootstrap_means_ge0.5.csv"), row.names = FALSE)
utils::write.csv(strict_selected, file.path(summary_dir, "bootstrap_means_gt0.5.csv"), row.names = FALSE)

# Summarize each domain's selected features and score coefficients.
frequency_weights = weights[weights$mode == "bst_freq_t0.5", , drop = FALSE]
combined_keys = do.call(paste, c(combined[keys], sep = "\r"))
weight_keys = do.call(paste, c(frequency_weights[keys], sep = "\r"))
if (!nrow(frequency_weights) || anyDuplicated(weight_keys) ||
  !setequal(weight_keys, combined_keys) || !is.numeric(frequency_weights$weight) ||
  any(!is.finite(frequency_weights$weight))) {
  stop("Invalid or incomplete weights for mode bst_freq_t0.5")
}
score_weights = frequency_weights$weight[match(combined_keys, weight_keys)]
mean_mask = combined$boot_mean * (combined$freq >= 0.5)
groups = unique(combined[c("component", "block")])
block_summaries = vector("list", nrow(groups))
for (i in seq_len(nrow(groups))) {
  g = groups[i, ]
  at = combined$component == g$component & combined$block == g$block
  block_summaries[[i]] = data.frame(component = g$component, block = g$block,
    candidate_features = sum(at), frequency_ge0.5_features = sum(combined$freq[at] >= 0.5),
    frequency_gt0.5_features = sum(combined$freq[at] > 0.5),
    nonzero_score_weights = sum(abs(score_weights[at]) > 1e-12),
    bootstrap_mean_weight_l2 = sqrt(sum(mean_mask[at]^2)),
    score_weight_l2 = sqrt(sum(score_weights[at]^2)), stringsAsFactors = FALSE)
}
block_summary = do.call(rbind, block_summaries)
utils::write.csv(block_summary, file.path(summary_dir, "block_summary.csv"), row.names = FALSE)
utils::write.csv(validation, file.path(summary_dir, "model_validation_summary.csv"), row.names = FALSE)

# Plot each component and domain, allowing at most 40 features per page.
manifests = list()
if (config$plots) {
  for (i in seq_len(nrow(groups))) {
    g = groups[i, ]
    part = selected[selected$component == g$component & selected$block == g$block, , drop = FALSE]
    if (!nrow(part)) next
    name = sprintf("bootstrap_means_%s_%s_freq_ge0.5.pdf", g$component, g$block)
    file = file.path(plot_dir, name)
    shape = plot_bootstrap_means(part, file, block_labels)
    manifests[[length(manifests) + 1L]] = data.frame(component = g$component,
      block = g$block, file = file.path("bootstrap_mean_plots", name),
      features = nrow(part), pages = shape$pages, width_inches = shape$width,
      height_inches = shape$height, status = "ok", stringsAsFactors = FALSE)
  }
}
plot_manifest = if (length(manifests)) {
  do.call(rbind, manifests)
} else {
  data.frame(
    component = character(), block = character(), file = character(), features = integer(),
    pages = integer(), width_inches = numeric(), height_inches = numeric(), status = character())
}
utils::write.csv(plot_manifest, file.path(summary_dir, "plot_manifest.csv"), row.names = FALSE)
writeLines(c(
  "Bootstrap means and score coefficients are distinct quantities.",
  "These displays use aligned bootstrap means and percentile confidence intervals.",
  "LC1 is sign-reversed for display; subsequent components retain the fitted orientation.",
  "The display export with frequency >= 0.50 includes every threshold-eligible feature.",
  "The export with frequency > 0.50 is an alternative display table excluding exact-threshold features.",
  "The frequency-selected score model uses training weights masked by frequency >= 0.50.",
  "Validation summaries are copied from computed model statistics; bootstrap display means are not used to recompute them.",
  "Surface-atlas illustrations and final manuscript artwork are composed separately."
), file.path(summary_dir, "weight_sources.txt"))

export_summary = list(path = summary_dir, inclusive_rows = nrow(selected),
  strict_rows = nrow(strict_selected), plots = plot_manifest, block_summary = block_summary)
