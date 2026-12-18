# Process simulated and bulk data for TAPE

Prepares simulated training data and real bulk data for TAPE model
training and prediction. The function performs variance filtering, gene
intersection, log transformation, and per-sample scaling.

## Usage

``` r
tape_process(simudata, real_bulk, variance_threshold = 0.98, scaler = "mms")
```

## Arguments

- simudata:

  A list returned by \[tape_simulate()\] containing simulated pseudobulk
  expression and proportions.

- real_bulk:

  Numeric matrix with genes in rows and samples in columns.

- variance_threshold:

  Numeric scalar in \`\[0, 1\]\`. Fractional rank used to define the
  variance cutoff independently for simulated and real bulk data.

- scaler:

  Character scalar. Either \`"mms"\` for min-max scaling or \`"ss"\` for
  standard scaling.

## Value

A named list with components:

- train_x:

  Numeric matrix of simulated training expression with samples in rows
  and genes in columns.

- train_y:

  Numeric matrix of simulated proportions with samples in rows and cell
  types in columns.

- test_x:

  Numeric matrix of processed real bulk expression with samples in rows
  and genes in columns.

- genename:

  Character vector of intersected gene names.

- celltypes:

  Character vector of cell-type names.

- samplename:

  Character vector of real bulk sample names.

## Details

The current implementation applies scaling row-wise after \`log1p\`
transformation, matching the intended sample-wise scaling direction.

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
dim(processed$train_x)
dim(processed$test_x)
} # }
```
