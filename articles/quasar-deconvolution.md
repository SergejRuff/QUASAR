# Get started

## Installation

``` r

# install.packages("pak")
pak::pak("SergejRuff/QUASAR")
```

The example datasets used throughout the documentation live in a
companion data package:

``` r

pak::pak("SergejRuff/QuasarDeconData")
```

All deep-learning methods in this package are built on `torch`. If this
is a fresh installation, run the following once:

``` r

torch::install_torch()
```

QUASAR uses `device = NULL` by default to select CUDA when available and
CPU otherwise. Set `device = "cpu"` or `device = "cuda"` to choose
explicitly. Device arguments for the other methods are documented on
their reference pages.

The examples below are not evaluated during rendering because
downloading data and training models can take substantial time.

``` r

library(quasar)
library(QuasarDeconData)
```

## What this package does

Bulk transcriptomics measures gene expression from mixtures of cell
types, so a difference between two samples can reflect a change in
cellular composition, a change within individual cell types, or both.
Cell-type deconvolution estimates those proportions from bulk data and
makes the two explanations separable.

The package provides three things:

- **QUASAR**, an uncertainty-aware deconvolution method that returns
  confidence and prediction intervals alongside point estimates.
- **Native R implementations** of Scaden, TAPE, DISSECT, and
  OmicsTweezer, written in `torch` for R with GPU support and direct
  `Seurat` / `SingleCellExperiment` compatibility.
- **Supporting utilities** for pseudo-bulk simulation, normalisation,
  evaluation metrics, and `.h5ad` interoperability.

## Deconvolve the COVID-19 test bulks with QUASAR

The companion data package provides a Seurat single-cell reference and
test pseudobulks with known proportions. The reference supplies the
training data; the target proportions are used only for evaluation.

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

Pass `sc_ref` directly to
[`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md).
Training pseudobulks are simulated internally using the `cell_type` and
`donor_id` reference metadata columns.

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

The output matrices have samples in rows and cell types in columns. At
the default `ci = 0.95`, confidence intervals describe epistemic
uncertainty in the estimated mean, while prediction intervals also
include aleatoric variability. The call uses the default ensemble size
and training settings.

### Evaluate point estimates

Score the predictions against the known proportions of the test bulks.
[`quasar_prop_metrics()`](https://sergejruff.github.io/QUASAR/reference/quasar_prop_metrics.md)
aligns samples and cell types by name.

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

## Where to go next

| If you want to | Go to |
|----|----|
| Inspect the model, reuse predictions, or explain genes | [**QUASAR**](https://sergejruff.github.io/QUASAR/articles/quasar.md) |
| Compare deconvolution methods, or use one in R instead of Python | **Deep learning methods** |
| Load the COVID-19, PBMC, or benchmark datasets | **Data** |
| Simulate pseudo-bulks, score predictions, read or write `.h5ad` | **Utilities** |
| Look up a specific function | **Reference** |

If you are new to the package, the **Data** page is the shortest route
to a working example: it shows how to load a single-cell reference and a
matching bulk matrix, which is the input every method expects.

## The shape of a deconvolution workflow

All four ported methods follow the same four stages, which is worth
internalising before reading any individual method page:

1.  **Simulate** pseudo-bulk training data from an annotated single-cell
    reference, with known cell-type proportions.
2.  **Process** the simulated and real bulk matrices onto a shared gene
    set, with variance filtering, log transformation, and per-sample
    scaling.
3.  **Train** a model to predict proportions from expression.
4.  **Predict** proportions for the real bulk samples.

The method pages show these stages explicitly. TAPE, DISSECT, and
OmicsTweezer also provide wrappers that run the full workflow in one
call.

## Citation

If you use QUASAR, cite the [QUASAR
preprint](https://doi.org/10.64898/2026.12.18.775067). If you use one of
the R implementations of Scaden, TAPE, DISSECT, or OmicsTweezer, please
cite **both** the [QUASAR
preprint](https://doi.org/10.64898/2026.12.18.775067) — for the R
implementation — **and** the original publication of the method. Full
references are given on each method’s page.

``` r

citation("quasar")
```
