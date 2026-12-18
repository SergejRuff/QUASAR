# Add expected-gradient explanations to a QUASAR fit

Uses the normalized target or training matrices stored in an existing
fit and attaches the result of
[`quasar_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap.md)
without retraining the ensemble.

## Usage

``` r
quasar_add_shap(
  fit,
  explain_on = c("bulk", "pseudobulk"),
  n_explain = 200L,
  n_background = 200L,
  n_samples = 50L,
  keep_genes = "top",
  keep_top_genes = 300L,
  target = c("distribution", "logits"),
  seed = NULL,
  verbose = 1
)
```

## Arguments

- fit:

  Result of
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md)
  containing model and bulks.

- explain_on:

  Explain "bulk" target samples or "pseudobulk" training samples. The
  normalized training pseudobulks provide the background.

- n_explain, n_background:

  Maximum number of explained and background samples, respectively; each
  is sampled without replacement.

- n_samples:

  Number of random background/interpolation draws per explained sample
  used to approximate expected gradients.

- keep_genes:

  Either "top", "all", or gene names to retain in local attribution
  arrays. Global summaries always include all input genes.

- keep_top_genes:

  Number of top genes per cell type whose union is retained for
  keep_genes = "top", based on the first member's mean absolute
  attribution.

- target:

  Either "distribution" to explain predicted mean, marginal variance,
  and negative Beta-marginal KL divergence, or "logits" to explain the
  first cell-type logits before softmax.

- seed:

  Optional random seed for R and torch.

- verbose:

  Numeric verbosity; values at least one print progress.

## Value

The fit list with its shap element replaced by the explanation result.

## Example data

The examples use
[QuasarDeconData](https://github.com/SergejRuff/QuasarDeconData).
Install it with `pak::pak("SergejRuff/QuasarDeconData")`. Data loading
and model fitting are not run automatically.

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
fit <- quasar_add_shap(fit, n_explain = 5, n_background = 10,
                       n_samples = 10, keep_top_genes = 20, seed = 1)
quasar_print_shap(fit)
} # }
```
