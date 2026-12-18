# Set reproducible random seeds for OmicsTweezer

Sets both the R random seed and the torch random seed.

## Usage

``` r
omics_set_seed(seed = 42L)
```

## Arguments

- seed:

  Integer scalar random seed.

## Value

Invisibly returns \`seed\`.

## Examples

``` r
if (FALSE) { # \dontrun{
# Install once if needed:
# pak::pak("SergejRuff/QuasarDeconData")
library(quasar)
library(QuasarDeconData)

# Seurat reference for generating training pseudobulks.
sc_ref <- load_cov_imm("train")

omics_set_seed(1)
# With random_state = NULL, simulation uses the seed set above.
sim <- omics_simulate(sc_ref, celltype_col = "cell_type", random_state = NULL)
} # }
```
