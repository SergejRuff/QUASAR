# Print an ensemble explanation summary

Prints settings and the top genes for each cell type. For distribution
targets, also prints the signs of mean and uncertainty effects.

## Usage

``` r
quasar_print_shap(shap_res, top = 10)
```

## Arguments

- shap_res:

  A result from
  [`quasar_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap.md)
  or a QUASAR fit with a shap element.

- top:

  Maximum number of genes printed per cell type.

## Value

The explanation object, invisibly.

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
quasar_print_shap(explanation)
} # }
```
