# Standalone synthetic data for public smoke checks. No participant measurements,
# identifiers, source-derived statistics, or private files are used.
# The return value supplies the data used by analysis/02_tasks.R.
# Sourcing this file does not consume random numbers.

plexus_synthetic_data = function(n_discovery = 96L, n_validation = 48L,
  seed = 271828L) {
  for (name in c("n_discovery", "n_validation", "seed")) {
    value = get(name)
    if (length(value) != 1L || !is.numeric(value) || is.na(value) ||
      !is.finite(value) || value < 1 || value != as.integer(value)) {
      stop(name, " must be a positive integer", call. = FALSE)
    }
  }
  if (n_discovery < 30L || n_validation < 12L) {
    stop("Synthetic checks need at least 30 discovery and 12 validation rows", call. = FALSE)
  }
  had_rng = exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng) old_rng <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_kind = RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_rng) {
      assign(".Random.seed", old_rng, envir = .GlobalEnv)
    } else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(as.integer(seed))

  blocks = list(mri = paste0("synthetic_mri_", seq_len(8L)),
    plexus = paste0("synthetic_plexus_", seq_len(4L)),
    prs_global = paste0("synthetic_prs_global_", seq_len(4L)),
    prs_celltype = paste0("synthetic_prs_celltype_", seq_len(6L)),
    clinical = c("Age", "Sex", "MINI_dx", "synthetic_symptoms",
      "synthetic_cognition", "TMT_BminusA_regression"))
  covariates = paste0("C", seq_len(10L))
  make_cohort = function(n, cohort) {
    id = if (cohort == "discovery") "subject_id" else "subject_id_mimicss"
    diagnosis = if (cohort == "discovery") rep(c("HC", "SZ", "SZA"), length.out = n) else rep("SZ", n)
    sex = rep(c("m", "f"), length.out = n)
    ancestry = matrix(rnorm(n * length(covariates)), nrow = n,
      dimnames = list(NULL, covariates))
    # Two common factors create learnable cross-block covariance. Diagnosis is
    # associated with the first factor but does not determine either factor.
    latent = cbind(rnorm(n) + ifelse(diagnosis == "HC", -.45, .45), rnorm(n))
    frame = stats::setNames(data.frame(sprintf("synthetic_%s_%04d", cohort, seq_len(n)),
      stringsAsFactors = FALSE), id)
    for (block in names(blocks)[names(blocks) != "clinical"]) {
      p = length(blocks[[block]])
      loading = rbind(rep(c(1.1, -.9, .7, .2), length.out = p),
        rep(c(.15, .3, -.8, 1.0), length.out = p))
      values = latent %*% loading + matrix(rnorm(n * p, sd = .38), nrow = n)
      if (block %in% c("prs_global", "prs_celltype")) {
        values = values + .12 * ancestry[, 1L] + .08 * ancestry[, 2L]
      }
      colnames(values) = blocks[[block]]
      frame = cbind(frame, as.data.frame(values))
    }
    frame$Age = 40 + 6 * latent[, 2L] + rnorm(n, sd = 3)
    frame$Sex = sex
    frame$MINI_dx = diagnosis
    frame$synthetic_symptoms = 35 + 5 * latent[, 1L] + rnorm(n, sd = 2)
    frame$synthetic_cognition = 50 - 4 * latent[, 1L] + 3 * latent[, 2L] + rnorm(n, sd = 2)
    frame$TMT_BminusA_regression = 25 + 3 * latent[, 2L] + rnorm(n, sd = 2)
    frame = cbind(frame, as.data.frame(ancestry))
    # Exercise fold-contained imputation without creating an empty feature.
    frame[[blocks$mri[[3L]]]][2L] = NA_real_
    frame$synthetic_cognition[3L] = NA_real_
    frame$C10[4L] = NA_real_
    frame[, c(id, unlist(blocks, use.names = FALSE), covariates), drop = FALSE]
  }
  discovery = make_cohort(as.integer(n_discovery), "discovery")
  validation = make_cohort(as.integer(n_validation), "validation")
  counts = rbind(data.frame(cohort = "discovery", diagnosis = names(table(discovery$MINI_dx)),
    n = as.integer(table(discovery$MINI_dx))),
  data.frame(cohort = "validation", diagnosis = "SZ", n = n_validation))
  features = c(unlist(blocks, use.names = FALSE), covariates)
  list(discovery = discovery, validation = validation, blocks = blocks,
    covariates = covariates,
    auxiliary = list(discovery = discovery[, c("subject_id", "MINI_dx")],
      validation = validation[, c("subject_id_mimicss", "MINI_dx")]),
    qc = list(mode = "synthetic",
      diagnosis_counts = counts,
      notes = "Synthetic data for software tests."),
    feature_mapping = data.frame(Feature = features,
      Modality = c(rep(names(blocks), lengths(blocks)), rep("prs_covars", length(covariates))),
      In_Mimics = TRUE, In_CDP = TRUE, stringsAsFactors = FALSE))
}
