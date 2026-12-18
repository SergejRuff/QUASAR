# Retrieve gene attributions with low ensemble agreement

Ranks gene/cell-type pairs by increasing absolute mean effect divided by
mean per-sample member standard deviation. Non-finite ratios are
excluded.

## Usage

``` r
quasar_shap_disagreement(
  shap_res,
  cell_type = NULL,
  top = 20,
  map = c("kl", "mean", "uncertainty")
)
```

## Arguments

- shap_res:

  A result from
  [`quasar_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap.md)
  or a QUASAR fit with a shap element.

- cell_type:

  Optional cell-type names to include; NULL includes all.

- top:

  Maximum number of rows returned across the selected cell types.

- map:

  Attribution summary: "kl" for the primary explanation map, "mean" for
  proportion effects, or "uncertainty" for variance effects. The latter
  two require distribution-target explanations.

## Value

A data frame of gene/cell-type pairs with the smallest finite agreement
ratios. May be empty when between-member spread is unavailable.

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
explanation <- quasar_shap(
  fit, bulk_matrix = fit$bulks$target_norm,
  n_explain = 5, n_background = 10, n_samples = 10,
  keep_top_genes = 20, seed = 1
)
quasar_shap_disagreement(explanation, map = "mean", top = 10)
} # }
```
