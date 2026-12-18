# QUASAR

## Workflow overview

![QUASAR workflow: simulated bulk generation, domain adaptation,
Dirichlet prediction, ensembles, bootstrap retraining, and proportion
estimates with uncertainty
intervals.](../reference/figures/quasar_overview.png)

QUASAR workflow. (A) Annotated single-cell data provide simulated bulk
mixtures and known cell-type proportions. (B) Composition-aware domain
adaptation combines real and simulated bulk data with a Dirichlet
predictor. (C-D) Deep ensembles and late-stage bootstrap retraining
quantify uncertainty. (E) QUASAR returns cell-type proportion estimates
with confidence and prediction intervals for the target bulk samples.

## Deconvolution with uncertainty intervals

QUASAR estimates cell-type proportions from bulk expression and returns
confidence and prediction intervals. This example uses a Seurat
reference to simulate training pseudobulks internally, then deconvolves
the independent COVID-19 test bulks from `QuasarDeconData`.

All examples are shown without execution during vignette rendering.
Install the package and companion data once if needed:

``` r

# install.packages("pak")
pak::pak("SergejRuff/QUASAR")
pak::pak("SergejRuff/QuasarDeconData")
# For a fresh torch installation:
torch::install_torch()
```

## Load the reference and test data

``` r

library(quasar)
library(QuasarDeconData)

# Single-cell reference (Seurat metadata: cell_type, donor_id)
sc_ref <- load_cov_imm("train")
sc_ref
table(sc_ref$cell_type)

# COVID-19 pseudo-bulk test data (1000 samples)
pbulk <- load_cov_pbulk(1)
bulk <- pbulk$bulk_expression_profiles   # genes x samples
truth <- pbulk$ground_truth_proportions  # samples x cell types
```

`sc_ref` supplies the single-cell training reference. `bulk` contains
the test samples, and `truth` is held aside for evaluation.

## Fit QUASAR

``` r

# Training pseudobulks are simulated from sc_ref internally.
fit <- quasar(
  bulk_e = bulk,
  ref = sc_ref,
  ct_name = "cell_type",
  patient_id_column = "donor_id",
  seed_num = 1
)

head(fit$cell_proportions)  # samples x cell types
head(fit$ci_lower)         # confidence interval: lower bound
head(fit$ci_upper)         # confidence interval: upper bound
head(fit$pi_lower)         # prediction interval: lower bound
head(fit$pi_upper)         # prediction interval: upper bound
```

The wrapper handles simulation, normalization, ensemble training, and
prediction. The example uses the default training settings.
`device = NULL` automatically selects CUDA when available and CPU
otherwise; use `"cpu"` or `"cuda"` to choose explicitly.

## Interpret the uncertainty

QUASAR combines domain adaptation with an extended flexible Dirichlet
(EFD) mixture output. The output distribution represents **aleatoric
uncertainty**, the variability around an individual predicted
composition. The ensemble and parametric-bootstrap refits estimate
**epistemic uncertainty**, the uncertainty in the estimated prediction
function.

- `cell_proportions` contains the ensemble-mean proportions.
- `ci_lower` and `ci_upper` contain confidence bounds based on epistemic
  uncertainty.
- `pi_lower` and `pi_upper` contain prediction bounds that also
  propagate aleatoric uncertainty.

These matrices have sample row names and cell-type column names. The
default interval level is 95%; set `ci` in
[`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md) to
change it. Inspect the fitted architecture, variance components, and
training diagnostics with:

``` r

quasar_print_model(fit)
quasar_uncertainty_report(fit)
quasar_mixup_report(fit)
```

## Evaluate the test predictions

Use `truth` from the test dataset for evaluation. The `fit$gt_prop`
element holds the proportions of the internally simulated training
pseudobulks.

``` r

metrics <- quasar_prop_metrics(
  estimated_proportions = fit$cell_proportions,
  ground_truth_proportions = truth
)
metrics$cell_type_rmse
metrics$pearson_celltype_cor
metrics$per_sample_jsd
```

### Interval calibration

[`quasar_picp_curve()`](https://sergejruff.github.io/QUASAR/reference/quasar_picp_curve.md)
compares nominal interval levels with coverage against `truth`. Use
`cell_type = "both"` for per-cell-type and pooled curves, and
`width = TRUE` to also return interval-width summaries.

``` r

calibration <- quasar_picp_curve(
  fit, gt = truth,
  cell_type = "both",
  interval = c("pi", "ci"),
  width = TRUE,
  return_data = TRUE,
  progress = FALSE
)

calibration$each$plot
calibration$all$plot
calibration$all$metrics
calibration$all$width_table
```

The dashed diagonal marks nominal coverage. Prediction intervals include
aleatoric uncertainty; confidence intervals describe uncertainty in the
mean, so their coverage against individual test compositions has a
different interpretation. By default, true zeros receive point-mass
coverage credit; use `zero_handling = "hit"` for interval-inclusion
scoring instead. Predictive curves use stored draws when available or
generate new Monte Carlo draws.

### Proportions by condition

[`quasar_prop_slope_plot()`](https://sergejruff.github.io/QUASAR/reference/quasar_prop_slope_plot.md)
draws boxplots and connects group means and medians. Its metadata frame
must start with three columns in this order: sample ID, condition, and
facet. Sample IDs must match the proportion matrix’s row names.

The groups below are **illustrative only**. Replace them with actual
metadata for the target bulk samples before interpreting condition
differences. The single-cell reference’s `donor_id` column is not
target-sample metadata.

``` r

meta <- data.frame(
  sample_id = rownames(fit$cell_proportions),
  condition = rep(c("group_1", "group_2"),
                  length.out = nrow(fit$cell_proportions)),
  cohort = "COVID-19 pseudobulks"
)

quasar_prop_slope_plot(
  proportions = fit$cell_proportions,
  meta = meta,
  celltypes = colnames(fit$cell_proportions)[1],
  condition_levels = c("group_1", "group_2"),
  stats = FALSE,
  title = "QUASAR estimated proportions (illustrative groups)"
)
```

Omit `celltypes` to plot all cell types. The connecting lines summarize
groups; they do not represent paired individuals. Known proportions can
also be plotted by passing `truth` as `proportions` with matching sample
metadata.

## Reuse the fitted model

[`quasar_predict()`](https://sergejruff.github.io/QUASAR/reference/quasar_predict.md)
accepts the fitted object. Its input must have the same gene set and
preprocessing as the training data. Here we reuse the already normalized
target matrix to obtain another interval level without retraining:

``` r

set.seed(1)
pred90 <- quasar_predict(
  fit,
  bulk_matrix = fit$bulks$target_norm,
  ci = 0.90,
  keep_draws = TRUE
)
head(pred90$cell_proportions)
head(pred90$pi_lower)
head(pred90$pi_upper)
```

With an ensemble, `keep_draws = TRUE` retains predictive draws in
`pi_draws`. They can be reused by
`quasar_picp_curve(pred90, gt = truth)`.

## Explain predictions with gene attributions

[`quasar_add_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_add_shap.md)
adds gene attributions to an existing fit. The small settings below
demonstrate the interface; increase the sample counts for an analysis.
`keep_top_genes` controls how many genes retain per-sample attributions.

``` r

# Small explanation example; increase these settings for an analysis.
fit <- quasar_add_shap(
  fit,
  n_explain = 5, n_background = 10, n_samples = 10,
  keep_top_genes = 20, seed = 1
)
quasar_print_shap(fit)
quasar_shap_top(fit, top = 10)
```

## Reference

Ruff, S., Tam, W., Bullerjahn, C., Beineke, A., & Jung, K. (2026).
QUASAR: Uncertainty-aware deep learning for cell-type deconvolution with
confidence and prediction interval estimation. *bioRxiv* \[Preprint\].
<https://doi.org/10.64898/2026.12.18.775067>
