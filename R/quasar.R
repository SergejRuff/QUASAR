
quasar_colors <- list(
  reset = "\033[0m",
  label = "\033[1;37m",
  value = "\033[36m",
  time  = "\033[1;32m",
  head  = "\033[35m\033[1m",
  warn  = "\033[33m"
)


quasar_ascii <- "Running
  \u2588\u2588\u2588\u2588\u2588\u2588  \u2588\u2588    \u2588\u2588  \u2588\u2588\u2588\u2588\u2588  \u2588\u2588\u2588\u2588\u2588\u2588\u2588  \u2588\u2588\u2588\u2588\u2588  \u2588\u2588\u2588\u2588\u2588\u2588
 \u2588\u2588    \u2588\u2588 \u2588\u2588    \u2588\u2588 \u2588\u2588   \u2588\u2588 \u2588       \u2588\u2588   \u2588\u2588 \u2588\u2588   \u2588\u2588
 \u2588\u2588    \u2588\u2588 \u2588\u2588    \u2588\u2588 \u2588\u2588\u2588\u2588\u2588\u2588\u2588 \u2588\u2588\u2588\u2588\u2588\u2588\u2588 \u2588\u2588\u2588\u2588\u2588\u2588\u2588 \u2588\u2588\u2588\u2588\u2588\u2588
 \u2588\u2588 \u2584\u2584 \u2588\u2588 \u2588\u2588    \u2588\u2588 \u2588\u2588   \u2588\u2588     \u2588\u2588\u2588 \u2588\u2588   \u2588\u2588 \u2588\u2588   \u2588\u2588
  \u2588\u2588\u2588\u2588\u2588\u2588   \u2588\u2588\u2588\u2588\u2588\u2588  \u2588\u2588   \u2588\u2588 \u2588\u2588\u2588\u2588\u2588\u2588\u2588 \u2588\u2588   \u2588\u2588 \u2588\u2588   \u2588\u2588
        \u2580\u2580
"


#' Print the QUASAR banner
#'
#' Prints a colored banner when verbosity is at least one.
#'
#' @return NULL invisibly.
#' @keywords internal
#' @md
#' @noRd
quasar_banner <- function(verbose = 1) {

  if (verbose >= 1) {
    cat(quasar_colors$head, quasar_ascii, quasar_colors$reset, sep = "")
  }

  invisible(NULL)
}


#' Format elapsed wall-clock time
#'
#' Computes elapsed time from the supplied start time.
#'
#' @return A string formatted as hours:minutes:seconds.
#' @keywords internal
#' @md
#' @noRd
quasar_elapsed <- function(start_time) {

  s <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  sprintf("%02d:%02d:%02d", floor(s / 3600), floor((s %% 3600) / 60), floor(s %% 60))
}


#' Format a console progress bar
#'
#' Clamps the filled portion to the specified display width.
#'
#' @return A character string representing the bar.
#' @keywords internal
#' @md
#' @noRd
quasar_progress_bar <- function(percent, width = 30L) {

  filled <- max(0L, min(width, round(percent / (100 / width))))

  paste0("[", strrep("\u2588", filled), strrep(" ", width - filled), "]")
}


#' Create an updating console status printer
#'
#' Tracks the number of previously printed lines to redraw a progress block.
#'
#' @return A function accepting a character vector of status lines.
#' @keywords internal
#' @md
#' @noRd
quasar_status_block <- function() {

  printed <- FALSE
  n_lines <- 0L

  function(lines) {
    if (printed) {
      cat(sprintf("\033[%dA", n_lines))
    }
    cat(paste0(lines, collapse = "\n"), "\033[K\n", sep = "")
    n_lines <<- length(lines)
    printed <<- TRUE
    flush.console()
    invisible(NULL)
  }
}


#' Format a colored status field
#'
#' Formats a numeric or character value beside its label.
#'
#' @return A colored character string.
#' @keywords internal
#' @md
#' @noRd
quasar_format_kv <- function(label, value, fmt = "%9.3f") {

  sprintf("%s%s%s %s%s%s",
          quasar_colors$label, label, quasar_colors$reset,
          quasar_colors$value, sprintf(fmt, value), quasar_colors$reset)
}


#' Print a console section boundary
#'
#' Prints a title and elapsed time between colored separator lines.
#'
#' @return NULL invisibly.
#' @keywords internal
#' @md
#' @noRd
quasar_rule <- function(title, elapsed, color = quasar_colors$label) {

  cat(sprintf("\n%s==================================%s\n", color, quasar_colors$reset))
  cat(sprintf("%s  %-18s%s%s%s%s\n", color, title, quasar_colors$reset,
              quasar_colors$time, elapsed, quasar_colors$reset))
  cat(sprintf("%s==================================%s\n\n", color, quasar_colors$reset))
}


#' Print a conditional progress message
#'
#' Formats and prints a message when verbosity is at least one.
#'
#' @return NULL invisibly.
#' @keywords internal
#' @md
#' @noRd
quasar_say <- function(verbose, fmt, ...) {

  if (verbose >= 1) {
    cat(sprintf("%s%s%s\n", quasar_colors$warn, sprintf(fmt, ...), quasar_colors$reset))
  }

  invisible(NULL)
}


#' Extract single-cell expression and metadata
#'
#' Accepts supported single-cell containers or an expression/metadata list
#' and checks gene names and cell dimensions.
#'
#' @return A list with expression and aligned metadata.
#' @keywords internal
#' @md
#' @noRd
quasar_extract_sc_data <- function(ref) {

  if (is.list(ref) && all(c("expression", "metadata") %in% names(ref))) {
    expression <- ref$expression
    metadata   <- as.data.frame(ref$metadata)

  } else if (inherits(ref, "SingleCellExperiment") || inherits(ref, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("SummarizedExperiment is required for this reference object")
    }
    assays     <- SummarizedExperiment::assayNames(ref)
    assay_name <- if ("counts" %in% assays) "counts" else assays[[1]]
    expression <- SummarizedExperiment::assay(ref, assay_name)
    metadata   <- as.data.frame(SummarizedExperiment::colData(ref))

  } else if (inherits(ref, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("SeuratObject is required for this reference object")
    }
    expression <- tryCatch(SeuratObject::GetAssayData(ref, layer = "counts"),
                           error = function(e) SeuratObject::GetAssayData(ref, slot = "counts"))
    metadata   <- as.data.frame(ref[[]])

  } else {
    stop("ref must be a supported single-cell object or a list with expression and metadata")
  }

  if (is.null(dim(expression)) || length(dim(expression)) != 2L) {
    stop("Single-cell expression must be a genes-by-cells matrix")
  }
  if (ncol(expression) != nrow(metadata)) {
    stop("Single-cell expression and metadata cell counts differ")
  }
  if (is.null(rownames(expression))) {
    stop("Single-cell expression requires gene row names")
  }
  if (is.null(colnames(expression))) {
    colnames(expression) <- paste0("cell_", seq_len(ncol(expression)))
  }

  if (!is.null(rownames(metadata)) && setequal(colnames(expression), rownames(metadata))) {
    metadata <- metadata[colnames(expression), , drop = FALSE]
  }
  rownames(metadata) <- colnames(expression)

  list(expression = expression, metadata = metadata)
}


#' Prepare reference and target data
#'
#' Distinguishes precomputed pseudobulks from single-cell references, aligns
#' shared genes, and prepares training proportions when available.
#'
#' @return A list containing mode and bulk_e, plus pb or ref_e and ref_m.
#' @keywords internal
#' @md
#' @noRd
quasar_build_pb <- function(bulk_e,
                            ref,
                            ct_name = NULL,
                            select_ct = NULL,
                            verbose = 1) {

  supplied <- is.list(ref) &&
    all(c("bulk_expression_profiles", "ground_truth_proportions") %in% names(ref))

  if (supplied) {

    pbmat <- as.matrix(ref$bulk_expression_profiles)
    gt    <- as.matrix(ref$ground_truth_proportions)

    if (is.null(rownames(pbmat))) {
      stop("bulk_expression_profiles needs gene names as rownames")
    }
    if (nrow(gt) != ncol(pbmat) && ncol(gt) == ncol(pbmat)) {
      gt <- t(gt)
    }
    if (nrow(gt) != ncol(pbmat)) {
      stop("Ground-truth and pseudobulk sample counts differ")
    }
    if (!is.null(rownames(gt)) && !is.null(colnames(pbmat)) && setequal(rownames(gt), colnames(pbmat))) {
      gt <- gt[colnames(pbmat), , drop = FALSE]
    }
    if (is.null(colnames(gt))) {
      colnames(gt) <- paste0("celltype_", seq_len(ncol(gt)))
    }

    if (!is.null(select_ct)) {
      keep <- intersect(select_ct, colnames(gt))
      if (!length(keep)) {
        stop("No selected cell types are present")
      }
      gt   <- gt[, keep, drop = FALSE]
      mass <- rowSums(gt)
      mass[mass == 0] <- 1
      gt   <- gt / mass
    }

    bulk_e <- bulk_e[rowSums(bulk_e) > 0, , drop = FALSE]

    shared <- intersect(rownames(bulk_e), rownames(pbmat))
    if (length(shared) < 2L) {
      stop("Fewer than two shared genes")
    }

    bulk_e <- bulk_e[shared, , drop = FALSE]
    pbmat  <- pbmat[shared, , drop = FALSE]

    return(list(
      mode   = "pseudobulk",
      pb     = list(bulk_expression_profiles = pbmat,
                    ground_truth_proportions = gt),
      bulk_e = bulk_e
    ))
  }

  if (is.list(ref) && all(c("expression", "metadata") %in% names(ref))) {
    ref_e <- ref$expression
    ref_m <- as.data.frame(ref$metadata)
    if (is.null(ct_name) || !ct_name %in% colnames(ref_m)) {
      stop("Cell type column is unavailable")
    }
  } else {
    extracted <- quasar_extract_sc_data(ref)
    ref_e     <- extracted$expression
    ref_m     <- as.data.frame(extracted$metadata)
  }

  if (is.null(ct_name)) {
    stop("ct_name is required for single-cell input")
  }

  bulk_e <- bulk_e[rowSums(bulk_e) > 0, , drop = FALSE]
  ref_e  <- ref_e[rowSums(ref_e) > 0, , drop = FALSE]
  shared <- intersect(rownames(bulk_e), rownames(ref_e))

  list(mode   = "singlecell",
       ref_e  = ref_e[shared, , drop = FALSE],
       ref_m  = ref_m,
       bulk_e = bulk_e[shared, , drop = FALSE])
}


#' Deconvolve bulk expression with QUASAR
#'
#' Prepares a single-cell reference or precomputed pseudobulks, normalizes the
#' training and target matrices, trains an ensemble, and predicts cell-type
#' proportions with uncertainty. Expected-gradient explanations are optional.
#'
#' @param bulk_e Numeric genes-by-samples target expression matrix with gene row
#'   names and sample column names.
#' @param ref A Seurat, SingleCellExperiment, or SummarizedExperiment reference;
#'   a list with expression (genes by cells) and metadata; or precomputed training
#'   data with bulk_expression_profiles (genes by samples) and
#'   ground_truth_proportions (samples by cell types).
#' @param ct_name Cell-type metadata column for a single-cell reference, such as
#'   "cell_type". This is passed as cell_type_column to \code{\link[=quasar_sim_bulk]{quasar_sim_bulk()}}.
#'   Not required for precomputed pseudobulks.
#' @param patient_id_column Optional donor metadata column, such as "donor_id",
#'   passed to \code{\link[=quasar_sim_bulk]{quasar_sim_bulk()}} for donor-aware sampling.
#' @param n_bulk_samples Number of simulated training pseudobulks. NULL uses
#'   1000 times the number of cell types. Ignored for precomputed pseudobulks.
#' @param cells_per_bulk Target number of cells per simulated pseudobulk.
#'   Ignored for precomputed pseudobulks.
#' @param seed_num Optional seed for simulation, training, and explanations.
#' @param shap Compute expected-gradient explanations after prediction.
#' @param shap_n_explain Maximum number of samples to explain.
#' @param shap_n_background Maximum number of training background samples.
#' @param shap_n_samples Number of background/interpolation draws per explained
#'   sample in the expected-gradient calculation.
#' @param shap_explain_on Explain target "bulk" samples or training "pseudobulk"
#'   samples. Both use training pseudobulks as the background.
#' @param shap_keep_genes Either "top", "all", or a character vector of genes
#'   whose per-sample attributions should be retained.
#' @param shap_keep_top_genes Number of top genes per cell type retained when
#'   shap_keep_genes is "top"; their union is selected using the first member.
#' @param shap_target Explain "distribution" (mean, variance, and negative
#'   Beta-marginal KL divergence) or "logits" (mean logits before softmax).
#' @param ... Additional arguments to \code{\link[=quasar_train]{quasar_train()}}, such as batch_size, lr,
#'   or mixup_target. Do not repeat arguments already supplied by this wrapper,
#'   including log_every, target_unlabeled, seed, and the named arguments above.
#' @inheritParams quasar_train
#' @inheritParams quasar_normalize_bulks
#'
#' @details
#' Single-cell input is converted to expression and metadata before simulation.
#' The single-cell path first restricts the reference to nonzero genes shared
#' with the target. Precomputed pseudobulks bypass simulation. Target variance
#' filtering and optional gene-group removal follow \code{\link[=quasar_normalize_bulks]{quasar_normalize_bulks()}}.
#' The target expression is also supplied to training for unlabeled adaptation.
#'
#' @return A list identified by quasar_object = "quasar_fit". Includes all
#'   prediction fields described in \code{\link[=quasar_predict]{quasar_predict()}}, plus model (the trained
#'   ensemble), shap (explanations or NULL), pb (training pseudobulks and truth),
#'   bulks (the result of \code{\link[=quasar_normalize_bulks]{quasar_normalize_bulks()}}), gt_prop (training truth),
#'   normalization, and train_args. gt_prop describes training samples, not the
#'   target samples; supply target truth separately when evaluating predictions.
#' @seealso \code{\link[=quasar_train]{quasar_train()}}, \code{\link[=quasar_predict]{quasar_predict()}}, \code{\link[=quasar_add_shap]{quasar_add_shap()}}
#' @section Example data:
#' The examples use \href{https://github.com/SergejRuff/QuasarDeconData}{QuasarDeconData}.
#' Install it with \code{pak::pak("SergejRuff/QuasarDeconData")}.
#' Data loading and model fitting are not run automatically.
#' @examples
#' \dontrun{
#' # Install once if needed:
#' # pak::pak("SergejRuff/QuasarDeconData")
#' library(quasar)
#' library(QuasarDeconData)
#'
#' # Single-cell reference used to simulate training pseudobulks.
#' sc_ref <- load_cov_imm("train")
#'
#' # Independent test bulks and their known proportions.
#' pbulk <- load_cov_pbulk(1)
#' bulk <- pbulk$bulk_expression_profiles   # genes x samples
#' truth <- pbulk$ground_truth_proportions  # samples x cell types
#' sc_ref
#' table(sc_ref$cell_type)
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' head(fit$cell_proportions)
#' }
#' @md
#' @export
quasar <- function(bulk_e,
                   ref,
                   ct_name = NULL,
                   patient_id_column = NULL,
                   n_ensemble = 5L,
                   n_bulk_samples = NULL,
                   cells_per_bulk = 500L,
                   n_steps = 5000L,
                   n_epochs = NULL,
                   seed_num = NULL,
                   verbose = 1,
                   var_cutoff = 0.1,
                   normalization = "cpm",
                   microarray_reverse_log2p1 = FALSE,
                   remove_gene_groups = NULL,
                   ci = 0.95,
                   retrain_fraction = 0.30,
                   precision_weight = 0.01,
                   n_sim = 10000L,
                   device = NULL,
                   architectures = list(m512 = list(encoder   = c(512, 256),
                                                    predictor = c(128, 64),
                                                    dropout   = c(0, 0, 0, 0))),
                   shap = FALSE,
                   shap_n_explain = 1000L,
                   shap_n_background = 1000L,
                   shap_n_samples = 200L,
                   shap_explain_on = c("bulk", "pseudobulk"),
                   shap_keep_genes = "top",
                   shap_keep_top_genes = 300L,
                   shap_target = c("distribution", "logits"),
                   ...) {

  verbose         <- as.numeric(verbose)
  shap_explain_on <- match.arg(shap_explain_on)
  shap_target     <- match.arg(shap_target)

  quasar_validate_architectures(architectures)

  if (!is.null(seed_num)) {
    set.seed(seed_num)
    torch_manual_seed(seed_num)
  }

  start_time <- Sys.time()
  quasar_banner(verbose)


  bulk_full <- bulk_e
  prep      <- quasar_build_pb(bulk_e, ref, ct_name, verbose = verbose)
  bulk_e    <- prep$bulk_e

  pb <- if (prep$mode == "pseudobulk") {
    prep$pb
  } else {
    quasar_sim_bulk(prep$ref_e, prep$ref_m,
                    n_bulk_samples    = n_bulk_samples,
                    cells_per_bulk    = cells_per_bulk,
                    cell_type_column  = ct_name,
                    patient_id_column = patient_id_column,
                    seet              = seed_num,
                    verbose           = verbose >= 1)
  }

  if (verbose)
    cat("\033[33mFiltering genes... [Still processing; please do not abort]\033[0m\n")


  # Full matrices (before the shared-gene step of quasar_build_pb), so the CPM of each side runs over its own genes as in
  # DISSECT; quasar_normalize_bulks takes the shared genes afterwards.
  norm_out <- quasar_normalize_bulks(ref_matrix = if (prep$mode == "pseudobulk") as.matrix(ref$bulk_expression_profiles) else pb$bulk_expression_profiles,
                                      target_matrix = bulk_full,
                                      var_cutoff = var_cutoff,
                                      normalization = normalization,
                                      microarray_reverse_log2p1 = microarray_reverse_log2p1,
                                      remove_gene_groups = remove_gene_groups)

  if (verbose && length(norm_out$removed_genes) > 0L)
    cat("\033[33m", length(norm_out$removed_genes), " genes removed by remove_gene_groups\033[0m", "\n", sep = "")


  if (verbose)
    cat("\033[33m", nrow(norm_out$pseudobulk_norm), " genes remain after variance filtering!\033[0m",
        "\n", sep = "")
 
  if (verbose >= 1) {
    cat("\033[90m", "-------------------------------", "\033[0m", "\n", sep = "")
    cat("\033[90m", "\033[1m", "Running deconvolution", "\033[0m", "\n", sep = "")
    cat("\033[90m", "-------------------------------", "\033[0m", "\n", sep = "")
  }

  model <- quasar_train(
    ...,
    pseudobulk       = norm_out$pseudobulk_norm,
    ground_truth     = pb$ground_truth_proportions,
    n_steps          = n_steps,
    n_epochs         = n_epochs,
    n_ensemble       = n_ensemble,
    architectures    = architectures,
    retrain_fraction = retrain_fraction,
    precision_weight = precision_weight,
    ci               = ci,
    n_sim            = n_sim,
    log_every        = 25L,
    device           = device,
    seed             = seed_num,
    verbose          = verbose,
    target_unlabeled = norm_out$target_norm
  )

  pred <- quasar_predict(model, norm_out$target_norm, 
                         ci = ci, n_sim = n_sim, verbose = 0)


  shap_res <- NULL

  if (isTRUE(shap)) {
    shap_res <- quasar_shap(
      model,
      bulk_matrix       = if (shap_explain_on == "bulk") norm_out$target_norm else norm_out$pseudobulk_norm,
      background_matrix = norm_out$pseudobulk_norm,
      n_explain         = shap_n_explain,
      n_background      = shap_n_background,
      n_samples         = shap_n_samples,
      keep_genes        = shap_keep_genes,
      keep_top_genes    = shap_keep_top_genes,
      explain_on        = shap_explain_on,
      target            = shap_target,
      seed              = seed_num,
      verbose           = verbose
    )
  }


  if (verbose >= 1) {
    quasar_rule("QUASAR complete", quasar_elapsed(start_time), quasar_colors$head)
  }

  c(pred, list(
    quasar_object = "quasar_fit",
    model         = model,
    shap          = shap_res,
    pb            = pb,
    bulks         = norm_out,
    gt_prop       = pb$ground_truth_proportions,

    normalization = norm_out$normalization_method,
    train_args    = model$train_args
  ))
}
