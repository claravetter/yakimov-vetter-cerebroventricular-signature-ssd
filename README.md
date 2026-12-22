# Multivariate cerebroventricular signature links genetic risk, cerebral morphology, and clinical phenotype in schizophrenia spectrum disorders

Analysis code accompanying:

Yakimov*, V., Vetter*, C., et al. (2026). Multivariate cerebroventricular signature links genetic risk, cerebral morphology, and clinical phenotype in schizophrenia spectrum disorders.

*Shared first authorship

TO BE ADDED: PREPRINT DOI

Analysis code for **“Multivariate cerebroventricular signature links genetic risk, cerebral morphology, and clinical phenotype in schizophrenia spectrum disorders.”** The workflow prepares CDP discovery and MIMICSS validation data, fits multiblock sparse partial least squares models, estimates feature stability, evaluates external associations, and runs nested cross-validation.

The analysis uses five domains: cerebral morphology, cerebroventricular morphology, global polygenic scores, partitioned polygenic scores, and clinical phenotype. MRI segmentation, polygenic score calculation, SEM, brain-age, plasma-biomarker and TRS analyses are outside this repository.

## Installation

Use R 4.5.1 with a working C++17 and Fortran toolchain. Package versions are specified in [config/dependencies.csv](config/dependencies.csv).

```sh
Rscript --vanilla scripts/bootstrap.R --install-dependencies
```

Setup installs dependencies into `.local/library` and builds the bundled `mlr3mbspls` source. This repository uses version **0.2.7**, commit `7ee7086b74f36e384443c2f88f9b2d741fdf6e42`. The upstream project is [claravetter/mlr3mbspls](https://github.com/claravetter/mlr3mbspls). Model-fitting commands check dependency versions and do not install packages.

## Run the analysis

Provide the input files described in [data/README.md](data/README.md). In RStudio, open [run_analysis.R](run_analysis.R), edit the settings at the top, and run the script from the repository directory. Its analysis sections source the numbered scripts below into the same R session, so the data, tasks and fitted models remain available for inspection.

The analysis follows this reading order:

| Script | Analysis step |
| --- | --- |
| [01_prepare_data.R](analysis/01_prepare_data.R) | Harmonize the two cohorts and assemble the five domains. |
| [02_tasks.R](analysis/02_tasks.R) | Create discovery and validation tasks and define the domain features. |
| [03_final_model.R](analysis/03_final_model.R) | Build the learning graph, tune sparsity, fit the three model variants and evaluate MIMICSS. |
| [04_nested_cv.R](analysis/04_nested_cv.R) | Run diagnosis-stratified nested cross-validation. |
| [05_export_results.R](analysis/05_export_results.R) | Export bootstrap-mean tables and figures. |

From a terminal, the same settings can be supplied as arguments:

```sh
Rscript --vanilla run_analysis.R \
  --profile=full --stage=all \
  --data-dir=/absolute/path/to/inputs \
  --output-dir=results/full \
  --workers=5
```

Use a new output directory for each run. Commands resolve code paths relative to the repository, so execution does not depend on the working directory.

| Option | Purpose |
| --- | --- |
| `--stage=all` | Prepare data, fit the final models, and run nested cross-validation. |
| `--stage=preprocess` | Prepare data and export cohort and feature summaries. |
| `--stage=final` | Prepare data and fit the final models with external evaluation. |
| `--stage=nested` | Prepare data and run nested cross-validation. |
| `--profile=smoke` | Use reduced computational budgets for a quick execution check. |
| `--input-mode=prepared` | Read prepared domain tables instead of the two input cohort tables. |
| `--plots=false` | Export numerical results without figures. |
| `--workers=5` | Set parallel workers for the nested stage. |

The full settings are in [config/analysis.R](config/analysis.R): final-model seed 10, nested-CV seed 20250825, up to five components, five inner folds, 1,500 candidate sparsity vectors per component, up to 500 permutations per test, and 500 bootstrap samples. Nested cross-validation uses five outer folds. The final model is tuned separately on the complete discovery cohort.

## Outputs and methods

`mlr3mbspls` performs the multiblock modelling: its graph, `TunerSeqMBsPLS`, learner fitting and prediction methods, and nested cross-validation functions are called directly in the analysis scripts. The surrounding R code prepares the study data and exports tables and figures; it does not implement a separate multiblock solver.

Each run writes preprocessing summaries, the tuning instance and selected sparsity matrix, outer-fold indices, fitted models, feature weights, bootstrap intervals and frequencies, participant scores, external statistics, and figures. Run configuration, source files, input hashes, package versions and completion status accompany the results. See [results/README.md](results/README.md) for the output layout.

The frequency-filtered score model uses training weights masked at selection frequency `>= 0.50`. Bootstrap-mean summaries are separate from these score coefficients. Paginated bootstrap plots are in `summary/bootstrap_mean_plots/`; the compact model weight plots can have dense labels.

[Analysis methods](docs/analysis_methods.md) describes preprocessing, model selection and inference, including the cohort-specific MRI/TIV transformation and the later-component deflation limitation of the pinned tuner.

Participant data, fitted models and generated run directories are excluded from version control. Keep these files in an authorized storage location.

## Tests and synthetic example

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla scripts/run_demo.R
```

The tests use synthetic data. The example runs final-model fitting, nested cross-validation and output generation without participant data. Reduced-budget results are for software testing.

The bundled `mlr3mbspls` package retains its upstream LGPL-3 license and authorship; see [vendor/LICENSE-mlr3mbspls](vendor/LICENSE-mlr3mbspls).
