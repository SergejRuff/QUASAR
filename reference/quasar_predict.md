# Predict cell-type proportions and uncertainty

Applies a trained QUASAR ensemble to expression data and combines member
predictions into proportions, variance components, and intervals.

## Usage

``` r
quasar_predict(
  model,
  bulk_matrix,
  ci = NULL,
  n_sim = NULL,
  return_variance = TRUE,
  keep_draws = FALSE,
  verbose = 0
)
```

## Arguments

- model:

  A model returned by
  [`quasar_train()`](https://sergejruff.github.io/QUASAR/reference/quasar_train.md)
  or a fit returned by
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md).

- bulk_matrix:

  Numeric genes-by-samples matrix on the training expression scale. All
  model genes must be present; named rows are reordered to match the
  model and extra genes are discarded. Without row names, rows must
  already be in training order and the gene count must match.

- ci:

  Nominal interval coverage; NULL uses the model setting.

- n_sim:

  Number of Monte Carlo predictive draws; NULL uses the model setting.

- return_variance:

  Logical, retained for the mean-only aggregation branch. The current
  implementation always computes uncertainty, so this argument does not
  suppress the returned variance components.

- keep_draws:

  Include the Monte Carlo array pi_draws for an ensemble. For a single
  member this field is NULL.

- verbose:

  Numeric verbosity; values at least one print a prediction summary.

## Value

A list with samples-by-cell-types matrices cell_proportions,
model_variance (between members), classical_variance (bootstrap refits),
epistemic_variance, dirichlet_variance (aleatoric), ci_lower, ci_upper,
pi_lower, and pi_upper. Also includes pred_per_member,
dirvar_per_member, a0_per_member (extended flexible Dirichlet
parameters), pred_retrain_per_member, celltypes, ci, and uncertainty.
When requested, pi_draws has dimensions draws by samples by cell types.

## Details

Prediction does not repeat gene filtering or CPM normalization. Prepare
inputs consistently with training. Network-level log1p and range scaling
still apply. For multiple members, confidence intervals use a Student t
critical value with M - 1 degrees of freedom and epistemic variance
equal to classical_variance plus model_variance / M. Prediction
intervals use composition draws including aleatoric uncertainty. With
one member, confidence bounds equal the mean and prediction bounds use a
normal approximation to the aleatoric variance. Lower prediction bounds
below one percent of the predicted mean are set to zero. Set the R seed
before prediction to reproduce Monte Carlo intervals.

## Example data

The examples use
[QuasarDeconData](https://github.com/SergejRuff/QuasarDeconData).
Install it with `pak::pak("SergejRuff/QuasarDeconData")`. Data loading
and model fitting are not run automatically.

## See also

[`quasar_train()`](https://sergejruff.github.io/QUASAR/reference/quasar_train.md),
[`quasar_picp_curve()`](https://sergejruff.github.io/QUASAR/reference/quasar_picp_curve.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# Install once if needed:
# pak::pak("SergejRuff/QuasarDeconData")
library(quasar)
library(QuasarDeconData)

# Single-cell reference used to simulate training pseudobulks.
sc_ref <- load_cov_imm("train")

# Independent test bulks and their known proportions.
pbulk <- load_cov_pbulk(1)
bulk <- pbulk$bulk_expression_profiles   # genes x samples
truth <- pbulk$ground_truth_proportions  # samples x cell types

# QUASAR simulates training pseudobulks from sc_ref internally.
fit <- quasar(
  bulk_e = bulk, ref = sc_ref,
  ct_name = "cell_type", patient_id_column = "donor_id",
  seed_num = 1
)
# Reuse the fitted model with the normalized test expression.
set.seed(1)
pred <- quasar_predict(fit, fit$bulks$target_norm, keep_draws = TRUE)
head(pred$cell_proportions)
} # }
```
