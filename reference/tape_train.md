# Train the TAPE autoencoder

Trains the TAPE autoencoder on simulated pseudobulk expression and
corresponding cell-type proportions.

## Usage

``` r
tape_train(train_x, train_y, batch_size = 128L, epochs = 128L, seed = 0L)
```

## Arguments

- train_x:

  Numeric matrix with samples in rows and genes in columns.

- train_y:

  Numeric matrix with samples in rows and cell types in columns.

- batch_size:

  Integer scalar. Batch size used for training.

- epochs:

  Integer scalar. Number of training epochs.

- seed:

  Integer scalar. Random seed used for reproducibility.

## Value

A trained model list containing \`encoder\` and \`decoder\`.

## Details

This function implements the TAPE autoencoder training procedure
described by Chen et al. (2022) in torch in R.

## Examples

``` r
if (FALSE) { # \dontrun{
# Install once if needed:
# pak::pak("SergejRuff/QuasarDeconData")
library(quasar)
library(QuasarDeconData)

# Seurat reference for generating training pseudobulks.
sc_ref <- load_cov_imm("train")

# Independent test bulks and their known proportions.
pbulk <- load_cov_pbulk(1)
bulk <- pbulk$bulk_expression_profiles   # genes x samples
truth <- pbulk$ground_truth_proportions  # samples x cell types

sim <- tape_simulate(sc_data = sc_ref, celltype_col = "cell_type",
                     random_state = 1)
processed <- tape_process(simudata = sim, real_bulk = bulk)
model <- tape_train(processed$train_x, processed$train_y, seed = 1)
} # }
```
