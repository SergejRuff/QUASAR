# Print a QUASAR model summary

Prints ensemble size, gene and cell-type counts, training schedule,
adaptation settings, and uncertainty settings.

## Usage

``` r
quasar_print_model(model)
```

## Arguments

- model:

  A model from
  [`quasar_train()`](https://sergejruff.github.io/QUASAR/reference/quasar_train.md)
  or a fit from
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md).

## Value

The model, invisibly.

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
quasar_print_model(fit)
} # }
```
