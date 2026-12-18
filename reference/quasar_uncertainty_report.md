# Summarize QUASAR variance components

Prints mean variance components across all samples and cell types.

## Usage

``` r
quasar_uncertainty_report(pred)
```

## Arguments

- pred:

  A prediction from
  [`quasar_predict()`](https://sergejruff.github.io/QUASAR/reference/quasar_predict.md)
  or a fit from
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md).

## Value

Invisibly, a list with mean model, classical, epistemic, and aleatoric
variance components.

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
quasar_uncertainty_report(fit)
} # }
```
