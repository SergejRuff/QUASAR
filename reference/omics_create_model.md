# Create an OmicsTweezer model

Builds the encoder and predictor modules for one OmicsTweezer
architecture. The encoder contains two fully connected blocks, and the
predictor contains two fully connected blocks followed by a linear
output layer and softmax.

## Usage

``` r
omics_create_model(feature_num, celltype_num, dims, drops)
```

## Arguments

- feature_num:

  Integer scalar. Number of input genes.

- celltype_num:

  Integer scalar. Number of output cell types.

- dims:

  Integer vector of length 4 specifying hidden-layer dimensions.

- drops:

  Numeric vector of length 4 specifying dropout probabilities.

## Value

A named list with components:

- encoder:

  Torch encoder module.

- predictor:

  Torch predictor module returning cell-type proportions.

## Details

In R torch, softmax over the feature axis of an \`N x F\` tensor is
specified with \`dim = 2\`.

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

sim <- omics_simulate(sc_data = sc_ref, celltype_col = "cell_type",
                      random_state = 1)
processed <- omics_process(simudata = sim, real_bulk = bulk)
model <- omics_create_model(
  feature_num = ncol(processed$train_x),
  celltype_num = ncol(processed$train_y),
  dims = c(256L, 128L, 64L, 32L), drops = c(0, 0, 0, 0)
)
} # }
```
