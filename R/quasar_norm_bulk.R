#' Calculate gene-wise variances
#'
#' Uses matrixStats with a base R fallback to calculate variance across samples.
#'
#' @param mat Numeric matrix with genes in rows and samples in columns.
#' @return A numeric vector of row variances.
#' @keywords internal
#' @noRd
quasar_row_variances <- function(mat) {

  tryCatch(matrixStats::rowVars(as.matrix(mat)),
           error = function(e) apply(as.matrix(mat), 1, var))
}


#' Remove specified gene groups
#'
#' Matches gene names against case-sensitive regular expressions for the mt and
#' rib groups and exact names for the other group.
#'
#' @param mat Matrix with gene names in its row names.
#' @param remove_gene_groups Named list with optional mt, rib, and other entries,
#'   or NULL to retain all genes. NULL entries are skipped.
#' @return The matrix with matching rows removed. Inputs without dimensions,
#'   rows, or row names are returned unchanged.
#' @keywords internal
#' @noRd
quasar_remove_gene_groups <- function(mat, remove_gene_groups) {

  if (is.null(remove_gene_groups) || is.null(dim(mat)) || nrow(mat) == 0L || is.null(rownames(mat))) {
    return(mat)
  }

  unknown <- setdiff(names(remove_gene_groups), c("mt", "rib", "other"))
  if (length(unknown) > 0L) {
    stop("remove_gene_groups may only contain 'mt', 'rib' and 'other' (got: ", paste(unknown, collapse = ", "), ")")
  }

  genes <- rownames(mat)
  drop  <- rep(FALSE, length(genes))

  for (group in c("mt", "rib")) {
    for (pattern in remove_gene_groups[[group]]) {
      drop <- drop | grepl(pattern, genes)
    }
  }

  if (!is.null(remove_gene_groups[["other"]])) {
    drop <- drop | genes %in% remove_gene_groups[["other"]]
  }

  mat[!drop, , drop = FALSE]
}





#' Scale columns to counts per million
#'
#' @param mat Numeric matrix with genes in rows and samples in columns.
#' @return A matrix scaled by column sums and multiplied by one million.
#'   Zero or non-finite column sums are replaced by one before scaling;
#'   non-finite output values are replaced by zero.
#' @keywords internal
#' @noRd
quasar_cpm_columns <- function(mat) {

  lib <- colSums(mat, na.rm = TRUE)
  lib[!is.finite(lib) | lib == 0] <- 1

  out <- sweep(mat, 2, lib, "/") * 1e6
  out[!is.finite(out)] <- 0

  out
}


#' Apply bulk matrix normalization
#'
#' @param mat Numeric matrix with genes in rows and samples in columns.
#' @param normalization Normalization method. Use "cpm" for counts per million
#'   or "none" to retain the input values.
#' @return A dense matrix with the original dimension names.
#' @keywords internal
#' @noRd
quasar_normalize_matrix <- function(mat, normalization) {

  out <- as.matrix(if (normalization == "cpm") quasar_cpm_columns(mat) else mat)
  dimnames(out) <- dimnames(mat)

  out
}


#' Normalize reference and target bulk matrices
#'
#' Filters and normalizes reference (pseudobulk) and target expression matrices,
#' then aligns shared genes in decreasing order of normalized reference variance.
#'
#' @param ref_matrix Numeric matrix containing reference/pseudobulk data, with
#'   genes in rows, samples in columns, and gene names as row names.
#' @param target_matrix Numeric matrix containing target bulk data, with genes
#'   in rows, samples in columns, and gene names as row names.
#' @param var_cutoff Numeric variance threshold applied only to the target
#'   matrix before normalization. Genes with variance strictly greater than
#'   this value are retained. Default is 0.1; NULL disables variance filtering.
#' @param normalization Character string specifying "cpm" (the default) for
#'   counts per million per sample, or "none" for no normalization.
#' @param microarray_reverse_log2p1 Logical. If TRUE, transform target values
#'   using 2^x - 1 and set negative values to zero before filtering and
#'   normalization. Default is FALSE.
#' @param remove_gene_groups Named list specifying genes to remove from both
#'   matrices, or NULL (the default) to disable gene-group removal. Allowed
#'   entries are mt and rib, each containing case-sensitive regular expressions
#'   matched against gene names, and other, containing exact gene names.
#'   Omitted or NULL entries are skipped. For example,
#'   list(mt = "^MT-", rib = "^RP[SL]", other = c("MALAT1")) removes matching
#'   mitochondrial, ribosomal, and explicitly named genes.
#'
#' @return A list containing:
#' \describe{
#'   \item{pseudobulk_norm}{Normalized reference matrix for retained genes.}
#'   \item{target_norm}{Normalized target matrix for retained genes.}
#'   \item{pseudobulk_raw}{Reference matrix for retained genes before normalization.}
#'   \item{target_raw}{Target matrix for retained genes before normalization,
#'     but after optional reversal of the log2(x + 1) transformation.}
#'   \item{genes}{Shared retained genes, ordered by decreasing variance in the
#'     normalized reference matrix. All returned matrices use this row order.}
#'   \item{removed_genes}{Genes removed by remove_gene_groups, excluding genes
#'     lost only through variance filtering or intersection.}
#'   \item{normalization_method}{Selected normalization method.}
#' }
#'
#' @details
#' Processing proceeds through optional target back-transformation, gene-group
#' removal from both matrices, and variance filtering of the target matrix only.
#' Each matrix is then normalized independently before intersecting gene names.
#' Consequently, CPM column sums are calculated over each matrix's available
#' genes before intersection; the returned columns need not sum to one million.
#' At least two shared genes must remain, otherwise an error is raised.
#'
#' @examples
#' # Create example reference and target matrices
#' set.seed(1)
#'
#' ref <- matrix(
#'   rpois(300, lambda = 10),
#'   nrow = 100,
#'   ncol = 3,
#'   dimnames = list(
#'     paste0("gene", 1:100),
#'     paste0("ref_sample", 1:3)
#'   )
#' )
#'
#' target <- matrix(
#'   rpois(300, lambda = 15),
#'   nrow = 100,
#'   ncol = 3,
#'   dimnames = list(
#'     paste0("gene", 1:100),
#'     paste0("target_sample", 1:3)
#'   )
#' )
#'
#' result <- quasar_normalize_bulks(
#'   ref_matrix = ref,
#'   target_matrix = target,
#'   var_cutoff = 0.1,
#'   normalization = "cpm"
#' )
#'
#' # Normalized matrices
#' dim(result$pseudobulk_norm)
#' dim(result$target_norm)
#'
#' # Retained genes
#' head(result$genes)
#'
#' @export
quasar_normalize_bulks <- function(ref_matrix,
                                   target_matrix,
                                   var_cutoff = 0.1,
                                   normalization = "cpm",
                                   microarray_reverse_log2p1 = FALSE,
                                   remove_gene_groups = NULL) {

  if (length(normalization) != 1L || !normalization %in% c("cpm", "none")) {
    stop("normalization must be 'cpm' or 'none'")
  }

  target_matrix <- if (microarray_reverse_log2p1) {
    x <- 2^as.matrix(target_matrix) - 1
    x[x < 0] <- 0
    x
  } else {
    target_matrix
  }

  genes_in      <- union(rownames(ref_matrix), rownames(target_matrix))
  ref_matrix    <- quasar_remove_gene_groups(ref_matrix, remove_gene_groups)
  target_matrix <- quasar_remove_gene_groups(target_matrix, remove_gene_groups)
  removed_genes <- setdiff(genes_in, union(rownames(ref_matrix), rownames(target_matrix)))

  ref_matrix    <- as.matrix(ref_matrix)
  target_matrix <- as.matrix(target_matrix)
  if (!is.null(var_cutoff)) {
    target_matrix <- target_matrix[quasar_row_variances(target_matrix) > var_cutoff, , drop = FALSE]
  }

  ref_norm    <- quasar_normalize_matrix(ref_matrix, normalization)
  target_norm <- quasar_normalize_matrix(target_matrix, normalization)

  keep_genes <- intersect(rownames(ref_norm), rownames(target_norm))
  if (length(keep_genes) < 2L) {
    stop("Fewer than two genes remain after filtering")
  }
  # genes ordered by decreasing pseudobulk variance (input order of the network)
  ref_var    <- quasar_row_variances(ref_norm[keep_genes, , drop = FALSE])
  keep_genes <- keep_genes[order(ref_var, decreasing = TRUE)]

  list(
    pseudobulk_norm      = ref_norm[keep_genes, , drop = FALSE],
    target_norm          = target_norm[keep_genes, , drop = FALSE],
    pseudobulk_raw       = ref_matrix[keep_genes, , drop = FALSE],
    target_raw           = target_matrix[keep_genes, , drop = FALSE],
    genes                = keep_genes,
    removed_genes        = removed_genes,
    normalization_method = normalization
  )
}
