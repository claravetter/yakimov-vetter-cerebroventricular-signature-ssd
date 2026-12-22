# Analysis outputs

Choose a new output directory for each run. The directory can contain participant-level scores and fitted models and must remain in authorized storage. Generated results are excluded from version control.

The main outputs are:

| Location | Contents |
| --- | --- |
| `preprocessing/` | Cohort counts, feature mapping and input preparation summaries. |
| `model/seed_010/` | Tuning instance and selected sparsity matrix, fitted models, weights, bootstrap summaries, scores and external statistics. |
| `model/seed_010/summary/` | Sign-oriented bootstrap-mean tables, aggregate model summaries and paginated weight plots. |
| `model/nested_cv/` | Outer-fold models and indices, batch registry and cross-validation metrics. |
| `provenance/` | Executed configuration, source files and R environment information. |
| `run_status.json` | Run state and any execution error. |

The final-model exports distinguish `raw`, confidence-interval-filtered and frequency-filtered weights. Participant score tables use a row index; the accompanying private identity mapping links rows to the input cohorts.

The serialized tuning instance records the final tuner result. The selected sparsity matrix is also exported as CSV. The outer-fold indices are saved separately; component-wise internal search archives and inner-fold indices are not exported.

`training_010.csv` reports the underlying unfiltered fit before bootstrap selection, as indicated by its `weight_basis` column. `validation_010.csv` reports the external statistics for each selected weight variant.

`scores_train_010.csv` and `scores_val_010.csv` retain model coordinates. Separate files, including `scores_train_oriented_010.csv`, reverse the first component for presentation. The same sign convention is applied to bootstrap means and interval bounds in `summary/`.

The frequency-filtered scores use training weights with selection frequency `>= 0.50`. Bootstrap-mean tables provide both inclusive (`>= 0.50`) and strict (`> 0.50`) selections. Paginated bootstrap plots use the inclusive selection; their bars show bootstrap means. Compact model weight plots show score coefficients with bootstrap intervals. These quantities need not coincide.
