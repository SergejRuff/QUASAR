# Normalize reference and target bulk matrices

Filters and normalizes reference (pseudobulk) and target expression
matrices, then aligns shared genes in decreasing order of normalized
reference variance.

## Usage

``` r
quasar_normalize_bulks(
  ref_matrix,
  target_matrix,
  var_cutoff = 0.1,
  normalization = "cpm",
  microarray_reverse_log2p1 = FALSE,
  remove_gene_groups = NULL
)
```

## Arguments

- ref_matrix:

  Numeric matrix containing reference/pseudobulk data, with genes in
  rows, samples in columns, and gene names as row names.

- target_matrix:

  Numeric matrix containing target bulk data, with genes in rows,
  samples in columns, and gene names as row names.

- var_cutoff:

  Numeric variance threshold applied only to the target matrix before
  normalization. Genes with variance strictly greater than this value
  are retained. Default is 0.1; NULL disables variance filtering.

- normalization:

  Character string specifying "cpm" (the default) for counts per million
  per sample, or "none" for no normalization.

- microarray_reverse_log2p1:

  Logical. If TRUE, transform target values using 2^x - 1 and set
  negative values to zero before filtering and normalization. Default is
  FALSE.

- remove_gene_groups:

  Named list specifying genes to remove from both matrices, or NULL (the
  default) to disable gene-group removal. Allowed entries are mt and
  rib, each containing case-sensitive regular expressions matched
  against gene names, and other, containing exact gene names. Omitted or
  NULL entries are skipped. For example, list(mt = "^MT-", rib =
  "^RP\[SL\]", other = c("MALAT1")) removes matching mitochondrial,
  ribosomal, and explicitly named genes.

## Value

A list containing:

- pseudobulk_norm:

  Normalized reference matrix for retained genes.

- target_norm:

  Normalized target matrix for retained genes.

- pseudobulk_raw:

  Reference matrix for retained genes before normalization.

- target_raw:

  Target matrix for retained genes before normalization, but after
  optional reversal of the log2(x + 1) transformation.

- genes:

  Shared retained genes, ordered by decreasing variance in the
  normalized reference matrix. All returned matrices use this row order.

- removed_genes:

  Genes removed by remove_gene_groups, excluding genes lost only through
  variance filtering or intersection.

- normalization_method:

  Selected normalization method.

## Details

Processing proceeds through optional target back-transformation,
gene-group removal from both matrices, and variance filtering of the
target matrix only. Each matrix is then normalized independently before
intersecting gene names. Consequently, CPM column sums are calculated
over each matrix's available genes before intersection; the returned
columns need not sum to one million. At least two shared genes must
remain, otherwise an error is raised.

## Examples

``` r
# Create example reference and target matrices
set.seed(1)

ref <- matrix(
  rpois(300, lambda = 10),
  nrow = 100,
  ncol = 3,
  dimnames = list(
    paste0("gene", 1:100),
    paste0("ref_sample", 1:3)
  )
)

target <- matrix(
  rpois(300, lambda = 15),
  nrow = 100,
  ncol = 3,
  dimnames = list(
    paste0("gene", 1:100),
    paste0("target_sample", 1:3)
  )
)

result <- quasar_normalize_bulks(
  ref_matrix = ref,
  target_matrix = target,
  var_cutoff = 0.1,
  normalization = "cpm"
)

# Normalized matrices
dim(result$pseudobulk_norm)
#> [1] 100   3
dim(result$target_norm)
#> [1] 100   3

# Retained genes
head(result$genes)
#> [1] "gene48"  "gene78"  "gene41"  "gene40"  "gene68"  "gene100"
```
