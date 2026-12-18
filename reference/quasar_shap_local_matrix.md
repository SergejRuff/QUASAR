# Extract local gene attributions across ensemble members

Selects one explained sample and one cell type from the stored local
maps.

## Usage

``` r
quasar_shap_local_matrix(
  shap_res,
  sample,
  cell_type,
  map = c("kl", "mean", "uncertainty")
)
```

## Arguments

- shap_res:

  A result from
  [`quasar_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap.md)
  or a QUASAR fit with a shap element.

- sample:

  Sample name or one-based index within the explained samples.

- cell_type:

  One cell-type name.

- map:

  "kl" selects the primary map (negative KL or logits, according to the
  explanation target); "mean" and "uncertainty" select distribution
  maps.

## Value

A retained-genes-by-members numeric matrix.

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
quasar_shap_local_matrix(explanation, sample = 1,
                         cell_type = explanation$cell_types[1], map = "mean")
} # }
```
