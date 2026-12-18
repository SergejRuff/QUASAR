# Simulate pseudo-bulk or spatial transcriptomics profiles from single-cell data

Generates pseudo-bulk expression profiles by sampling cells from a
single-cell reference according to Dirichlet-drawn cell-type fractions.
With `mode = "spatial"` the same machinery produces spot-level profiles
instead, pooling only a handful of cells per spot and restricting each
spot to a small number of cell types. Optionally returns per-cell-type
signature profiles and a global signature matrix.

## Usage

``` r
quasar_sim_bulk(
  ...,
  n_bulk_samples = NULL,
  cells_per_bulk = 500,
  mode = c("bulk", "spatial"),
  cells_per_spot_range = c(5L, 11L),
  celltypes_per_spot_range = c(1L, 5L),
  spatial_background = 1e-06,
  cell_type_column = "cell_type",
  patient_id_column = NULL,
  select_ct = NULL,
  dirich_alpha = 1,
  seet = 1,
  sparse = TRUE,
  sparse_prob = 0.5,
  rare = FALSE,
  rare_percentage = 0.4,
  return_used_samples = FALSE,
  return_patient_metadata = FALSE,
  return_signature_matrix = FALSE,
  verbose = TRUE
)
```

## Arguments

- ...:

  The single-cell reference, supplied in one of two forms:

  - A single object: a `Seurat` object (counts taken from the `"RNA"`
    assay) or a `SingleCellExperiment` (counts taken from `counts()`).

  - Two objects: a genes \\\times\\ cells count matrix followed by a
    cell-metadata `data.frame` whose row names match the column names of
    the count matrix.

- n_bulk_samples:

  Integer number of pseudo-bulk samples to generate. If `NULL`
  (default), `1000 * (number of cell types)` samples are generated.

- cells_per_bulk:

  Integer target number of cells per pseudo-bulk sample. Flooring
  cell-type allocations can reduce the realized total. Default `500`.
  Ignored when `mode = "spatial"`, where the pool size is drawn per spot
  from `cells_per_spot_range`.

- mode:

  Character scalar selecting the simulation type. `"bulk"` (default)
  pools `cells_per_bulk` cells per sample from a symmetric Dirichlet
  over all cell types. `"spatial"` emulates spot-level transcriptomics:
  each spot keeps only a few cell types and pools a small, randomly
  drawn number of cells.

- cells_per_spot_range:

  Integer vector of length two giving the inclusive range from which the
  number of cells per spot is drawn uniformly when `mode = "spatial"`.
  Default `c(5, 11)`.

- celltypes_per_spot_range:

  Integer vector of length two giving the inclusive range from which the
  number of cell types present in a spot is drawn uniformly when
  `mode = "spatial"`. Default `c(1, 5)`, capped at the number of
  available cell types.

- spatial_background:

  Numeric scalar giving the Dirichlet concentration assigned to cell
  types that are *not* selected for a spot when `mode = "spatial"`. A
  small positive value leaves trace amounts rather than exact zeros in
  the drawn fractions; integer allocation can still yield zero cells for
  these types. Default `1e-6`.

- cell_type_column:

  Name of the metadata column holding cell-type labels. Default
  `"cell_type"`.

- patient_id_column:

  Optional name of a metadata column holding patient/donor IDs. When
  supplied, each pseudo-bulk is drawn from a single donor where that
  donor has cells of the required type (falling back to the full
  cell-type pool otherwise). Default `NULL` (no patient structure).

- select_ct:

  Optional character vector restricting which cell types are used (and
  fixing their order in the output). Default `NULL` (all cell types, in
  order of first appearance). Each selected type should have cells in
  the reference.

- dirich_alpha:

  Concentration parameter of the symmetric Dirichlet used to draw
  cell-type fractions. Smaller values give more skewed mixtures. Default
  `1` (uniform over the simplex).

- seet:

  Integer random seed (passed to `set.seed`) for reproducibility.
  Default `1`.

- sparse:

  Logical; if `TRUE` (default), redraw fractions for a subset of bulk
  samples with low Dirichlet concentrations for randomly selected cell
  types. Ignored in spatial mode and for a single cell type.

- sparse_prob:

  Fraction of bulk samples selected for sparse mixtures when
  `sparse = TRUE`. The number selected is
  `as.integer(n_bulk_samples * sparse_prob)`. Must be between zero and
  one; default `0.5`.

- rare:

  Logical; if `TRUE`, force a random subset of cell-type fractions to
  small values in `[0, 0.03]` before renormalisation, to emulate rare
  populations. Default `FALSE`; ignored in spatial mode.

- rare_percentage:

  Probability that a given cell-type fraction is made rare when
  `rare = TRUE`. Default `0.4`.

- return_used_samples:

  Logical; if `TRUE`, include the per-sample, per-cell-type cell indices
  that were drawn. Indices refer to the aligned and cell-type-filtered
  reference matrix. Default `FALSE`.

- return_patient_metadata:

  Logical; if `TRUE` and `patient_id_column` is set, include a data
  frame mapping each pseudo-bulk to its source donor. Default `FALSE`.

- return_signature_matrix:

  Logical; if `TRUE`, also compute per-cell-type signature profiles (one
  genes \\\times\\ bulk matrix per cell type) and a global genes
  \\\times\\ cell-types signature matrix. Default `FALSE`.

- verbose:

  Logical; if `TRUE` (default), print the header, progress bars, and
  timing summary. If `FALSE`, nothing is printed.

## Value

A named list containing:

- `bulk_expression_profiles`:

  Genes \\\times\\ `n_bulk_samples` matrix of summed pseudo-bulk counts.

- `ground_truth_proportions`:

  `n_bulk_samples` \\\times\\ cell-types matrix of realized proportions
  (rows sum to 1).

- `cells_per_sample`:

  Integer vector giving the realized number of cells allocated to each
  sample after flooring or rounding and the empty-allocation correction.
  Can vary in both modes.

- `used_samples_by_ct`:

  (if `return_used_samples`) list of length `n_bulk_samples`, each a
  per-cell-type list of drawn cell indices.

- `bulk_patient_metadata`:

  (if `return_patient_metadata` and patient mode) data frame mapping
  `sample_id` to `patient_id`.

- `bulk_signature_profiles`:

  (if `return_signature_matrix`) list of per-cell-type genes \\\times\\
  bulk mean-expression matrices, with zero columns for samples lacking
  that cell type.

- `global_signature_matrix`:

  (if `return_signature_matrix`) genes \\\times\\ cell-types matrix
  averaging each signature across all samples, including zero columns
  for absent cell types.

- `timing`:

  list with `pseudobulk_seconds`, `signature_seconds`, and
  `total_seconds`. Signature time is `NA` when signatures are not
  requested.

## Details

In `mode = "bulk"`, cell-type fractions are drawn from a symmetric
Dirichlet. With `sparse = TRUE`, a subset of samples is redrawn after
setting the concentration of a uniformly drawn number of cell types (one
through the number of cell types minus one) to `1e-6`. The remaining
types retain `dirich_alpha`. Fractions are then optionally modified by
the `rare` mask, renormalised per sample, and turned into integer cell
counts by `floor(fraction * cells_per_bulk)` (each bulk is guaranteed at
least one cell).

In `mode = "spatial"`, each spot first draws how many cell types it
contains, then a Dirichlet whose concentration is `dirich_alpha` for the
selected types and `spatial_background` for the rest. The number of
cells in the spot is drawn uniformly from `cells_per_spot_range` and
allocated by `round(fraction * n_cells)` rather than `floor`, because
flooring a handful of cells would empty most spots. The `sparse` and
`rare` arguments are ignored in this mode, since sparsity is already
imposed by the per-spot cell-type selection.

In both modes cells are then sampled with replacement from the reference
and summed, so the returned `ground_truth_proportions` reflect the
*realized* allocations rather than the raw Dirichlet draws. Flooring or
rounding can change the total cell count from the requested or drawn
pool size. Any empty allocation is assigned one cell.

## Examples

``` r

## Tiny synthetic reference: 1000 genes, 3 cell types, 100 cells each
set.seed(1)
n_genes        <- 1000
cell_types     <- c("Tcell", "Bcell", "Mono")
cells_per_type <- 100
n_cells        <- length(cell_types) * cells_per_type

counts <- matrix(
  rpois(n_genes * n_cells, lambda = 5),
  nrow = n_genes, ncol = n_cells
)
rownames(counts) <- paste0("gene_", seq_len(n_genes))
colnames(counts) <- paste0("cell_", seq_len(n_cells))

meta <- data.frame(
  cell_type = rep(cell_types, each = cells_per_type),
  row.names = colnames(counts)
)

## Generate 50 pseudo-bulks targeting 100 cells each, with signatures
res <- quasar_sim_bulk(
  counts, meta,
  n_bulk_samples          = 50,
  cells_per_bulk          = 100,
  return_signature_matrix = TRUE,
  verbose                 = FALSE
)

dim(res$bulk_expression_profiles)   # 1000 x 50
#> [1] 1000   50
head(res$ground_truth_proportions)  # rows sum to 1
#>               Tcell     Bcell       Mono
#> sample_1 0.04081633 0.4897959 0.46938776
#> sample_2 0.25252525 0.3838384 0.36363636
#> sample_3 0.71717172 0.2222222 0.06060606
#> sample_4 0.03030303 0.9696970 0.00000000
#> sample_5 0.00000000 0.4949495 0.50505051
#> sample_6 0.43877551 0.3877551 0.17346939
dim(res$global_signature_matrix)    # 1000 x 3
#> [1] 1000    3

## Spatial spots: few cells and few cell types per spot
spots <- quasar_sim_bulk(
  counts, meta,
  n_bulk_samples = 200,
  mode           = "spatial",
  verbose        = FALSE
)

dim(spots$bulk_expression_profiles)  # 1000 x 200
#> [1] 1000  200
range(spots$cells_per_sample)        # realized totals after rounding
#> [1]  4 12
table(rowSums(spots$ground_truth_proportions > 0))
#> 
#>  1  2  3 
#> 74 85 41 

```
