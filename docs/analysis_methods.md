# Analysis methods

`run_analysis.R` runs the numbered scripts in `analysis/`. Data preparation and task construction precede model fitting, nested cross-validation and summary exports. The scripts call `mlr3mbspls` directly for the learning graph, sequential sparsity tuner, multiblock model, bootstrap selection, external prediction and nested cross-validation. The analysis-specific code supplies the cohort definitions, parameters and output tables.

## Cohorts and feature preparation

The discovery cohort comprises 222 CDP participants: 128 healthy controls, 61 participants with schizophrenia and 33 with schizoaffective disorder. Independent evaluation uses 42 MIMICSS participants with schizophrenia. Five domains enter the model: cerebral morphology, cerebroventricular morphology, global polygenic scores, partitioned polygenic scores and clinical phenotype.

The preparation stage harmonizes clinical names and units, excludes bipolar diagnoses and missing sex, intersects participants across biological domains, and applies clinical missingness filters. Discovery clinical features with more than 30% missing values are removed; rows exceeding the 30% missingness threshold are also removed. Features with at least 90% of observations in one value category are removed in discovery. The resulting feature schema is applied to MIMICSS. These feature eligibility filters use the full discovery cohort before cross-validation. The row-missingness denominator includes the identifier column.

Cerebroventricular measures are divided by estimated total intracranial volume in both cohorts. The discovery cerebral block retains its supplied values. Every validation cerebral feature is divided by intracranial volume, including cortical thickness and mean curvature. This cohort asymmetry and the scaling of nonvolume measures affect interpretation of external performance.

The learning graph converts character columns to factors, applies treatment encoding, imputes missing values using five-nearest-neighbor models, adjusts both genetic domains for ancestry components C1–C10, and scales features. Transformations are fitted on the training partition and applied to its validation partition. Diagnosis remains a clinical feature and defines the cross-validation strata; the model estimates associations between domains.

## Model fitting and selection

The analysis uses `mlr3mbspls` 0.2.7 at commit `7ee7086b74f36e384443c2f88f9b2d741fdf6e42`. The full configuration is specified in `config/analysis.R`.

Sequential component selection considers up to five components. For each component, a randomized search evaluates up to 1,500 block-specific sparsity vectors using five-fold cross-validation. The objective is mean absolute cross-domain score correlation (MAC). Domain-pair connectivity is fixed rather than tuned.

Fold-specific out-of-sample permutation p-values are combined using square-root-sample-size-weighted Stouffer aggregation. A running maximum across successive components is compared with alpha 0.05 for sequential stopping. The implementation retains the first component if stopping occurs at that component. Each test requests a maximum of 500 permutations with early stopping enabled.

Final tuning and fitting use all discovery participants with seed 10. A separate diagnosis-stratified five-by-five-fold nested analysis uses seed 20250825 and excludes the bootstrap-selection step from its learning graph. Outer test participants are held out from the corresponding model training and tuning.

The pinned tuner has a limitation for later components: after fold-specific deflation, it additionally deflates the inner-fold matrices using component weights fitted to the complete tuner input, including that inner validation fold. Consequently, later-component tuning does not maintain strict separation of inner training and validation information. This does not fit models to the independent MIMICSS cohort; within nested cross-validation, the tuner receives only the outer training subset.

## Bootstrap stability and score construction

The final analysis evaluates raw, confidence-interval-filtered and frequency-filtered model variants. It draws 500 nonparametric row bootstrap samples from the preprocessed discovery blocks and refits the model with fixed tuned sparsity constraints. Preprocessing and sparsity tuning are not repeated within bootstrap samples.

Bootstrap components are matched to the reference solution and signs aligned within domains. Component draws with insufficient matching correlation are rejected. Nonzero selection frequencies, bootstrap means and 95% percentile intervals are calculated from accepted matched draws. The resulting uncertainty is conditional on the fitted preprocessing and selected sparsity constraints.

Frequency-filtered participant scores and external statistics use the original training weights multiplied by an indicator for bootstrap selection frequency `>= 0.50`. They do not use bootstrap mean weights. The summary tables contain sign-oriented bootstrap means, with both `>= 0.50` and `> 0.50` feature selections. Paginated bootstrap plots use the inclusive threshold. Compact model weight plots use filtered training weights with bootstrap intervals.

Model-coordinate scores are retained, and separate presentation exports reverse LC1 while leaving LC2 unchanged. Reversing an interval changes its bounds to minus the original upper and minus the original lower bound.

## External evaluation

The discovery-fitted transformations and weights are applied to MIMICSS. External association is summarized by MAC across the five domain scores. The fixed set of ten domain pairs is used, with undefined pair correlations contributing zero to the reported mean.

External permutation tests request at most 500 draws. The implementation can stop after 101 draws and then checks in increments of 50. For an early-stopped test, the reported estimate is `(exceedances + 1) / executed_draws`; a completed test uses `(exceedances + 1) / (requested_draws + 1)`. These stopping and denominator conventions should be considered when interpreting the exploratory p-values.
