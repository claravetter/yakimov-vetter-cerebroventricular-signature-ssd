# PLEXUS MB-sPLS analysis parameters.
# This file contains no participant data or machine-specific paths.
list(
  profile = "full",
  package_version = "0.2.7",
  package_commit = "7ee7086b74f36e384443c2f88f9b2d741fdf6e42",
  final_seed = 10L,
  nested_seed = 20250825L,
  ncomp = 5L,
  folds = 5L,
  inner_folds = 5L,
  tuning_strategy = "random_search",
  tuner_budget = 1500L,
  early_stopping = TRUE,
  n_perm_tuning = 500L,
  n_perm_final = 500L,
  bootstrap_reps = 500L,
  validation_reps = 500L,
  performance_metric = "mac",
  frequency_thresholds = 0.5,
  stages = c("final", "nested"),
  plots = TRUE,
  nested_workers = 1L,
  strict_plot_errors = TRUE,
  expected_discovery_n = 222L,
  expected_validation_n = 42L
)
