# Clone a trained TAPE model

Internal helper that creates an independent copy of a trained TAPE model
by copying encoder and decoder state dictionaries in memory.

## Usage

``` r
tape_clone_model(model)
```

## Arguments

- model:

  A trained TAPE model.

## Value

A new model list with the same weights as \`model\`.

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
model_copy <- tape_clone_model(model)
} # }
```
