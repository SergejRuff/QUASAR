#' Build a normalized-input member predictor
#'
#' Returns predicted means and Beta-marginal precision matching the extended
#' flexible Dirichlet moments.
#'
#' @return A function accepting a normalized expression tensor.
#' @keywords internal
#' @md
#' @noRd
quasar_member_predictor <- function(member) {

  net <- member$net
  net$eval()

  # per-type concentration whose Beta marginal matches the flexible-Dirichlet mean and variance
  function(z) {
    out <- net$forward_normalized(z)
    list(mu = out$mu, a0 = (out$mu * (1 - out$mu) / out$var$clamp(min = 1e-12) - 1)$clamp(min = 1e-6))
  }
}


#' Calculate Beta marginal KL divergence
#'
#' Evaluates the analytic KL divergence for pairs of Beta shape tensors.
#'
#' @return A tensor of elementwise divergences.
#' @keywords internal
#' @md
#' @noRd
quasar_beta_kl <- function(a1, b1, a2, b2) {
  quasar_lbeta <- function(a, b) torch_lgamma(a) + torch_lgamma(b) - torch_lgamma(a + b)
  quasar_lbeta(a2, b2) - quasar_lbeta(a1, b1) + (a1 - a2) * torch_digamma(a1) + (b1 - b2) * torch_digamma(b1) +
    (a2 - a1 + b2 - b1) * torch_digamma(a1 + b1)
}

#' Approximate expected gradients
#'
#' Samples backgrounds and interpolation points, evaluates target gradients,
#' and averages input-difference-weighted gradients in chunks.
#'
#' @return A named list of sample-by-gene-by-output attribution arrays.
#' @keywords internal
#' @md
#' @noRd
quasar_expgrad <- function(target_fn, X, background, n_samples = 50L, chunk_size = 8L, on_chunk = NULL) {
  N <- as.integer(X$size(1)); G <- as.integer(X$size(2)); B <- as.integer(background$size(1))
  S <- as.integer(n_samples)
  maps   <- NULL
  chunks <- split(seq_len(N), ceiling(seq_len(N) / max(1L, as.integer(chunk_size))))
  for (ci in seq_along(chunks)) {
    idx  <- chunks[[ci]]; n <- length(idx)
    rows <- rep(idx, each = S)
    xr   <- X[rows, , drop = FALSE]
    xb   <- background[sample.int(B, n * S, replace = TRUE), , drop = FALSE]
    tt   <- torch_tensor(matrix(stats::runif(n * S), ncol = 1), dtype = X$dtype, device = X$device)
    diff <- xr - xb
    z    <- (xb + tt * diff)$detach()$requires_grad_(TRUE)
    targets <- target_fn(z, rows)
    K <- as.integer(targets[[1]]$size(2))
    if (is.null(maps)) maps <- lapply(targets, function(t) array(0, c(N, G, K)))
    for (nm in names(targets)) for (k in seq_len(K)) {
      g <- autograd_grad(targets[[nm]][, k]$sum(), z, retain_graph = TRUE)[[1]]
      maps[[nm]][idx, , k] <- as.array((diff * g)$view(c(n, S, G))$mean(dim = 2)$cpu())
    }
    rm(z, targets); gc(verbose = FALSE)
    if (!is.null(on_chunk)) on_chunk(ci, length(chunks))
  }
  maps
}

#' Explain predictive distribution outputs
#'
#' Builds mean, variance, and negative-KL targets for expected gradients using
#' Beta marginals matched to predictive moments.
#'
#' @return Attribution arrays named mean, uncertainty, and kl.
#' @keywords internal
#' @md
#' @noRd
quasar_expgrad_distribution <- function(predictor, X, background, n_samples = 50L, chunk_size = 8L,
                                        on_chunk = NULL, eps = 1e-6) {
  ref     <- with_no_grad(predictor(X))
  alpha_x <- (ref$mu * ref$a0)$clamp(min = eps)
  beta_x  <- ((1 - ref$mu) * ref$a0)$clamp(min = eps)
  quasar_target_fn <- function(z, rows) {
    p   <- predictor(z)
    kl  <- quasar_beta_kl(alpha_x[rows, , drop = FALSE], beta_x[rows, , drop = FALSE],
                          (p$mu * p$a0)$clamp(min = eps), ((1 - p$mu) * p$a0)$clamp(min = eps))
    list(mean = p$mu, uncertainty = p$mu * (1 - p$mu) / (p$a0 + 1), kl = -kl)
  }
  quasar_expgrad(quasar_target_fn, X, background, n_samples, chunk_size, on_chunk)
}

#' Explain proportion logits
#'
#' Applies expected gradients to the first cell-type logits of a network.
#'
#' @return A samples-by-genes-by-cell-types attribution array.
#' @keywords internal
#' @md
#' @noRd
quasar_expgrad_logits <- function(net, X, background, n_samples = 50L, chunk_size = 8L, on_chunk = NULL) {
  net$eval()
  K <- net$outputdim
  quasar_target_fn <- function(z, rows) list(logits = net$net(z)[, seq_len(K), drop = FALSE])
  quasar_expgrad(quasar_target_fn, X, background, n_samples, chunk_size, on_chunk)$logits
}

#' Summarize gene effects over samples
#'
#' Averages signed or absolute sample-level attribution arrays.
#'
#' @return A genes-by-cell-types matrix.
#' @keywords internal
#' @md
#' @noRd
quasar_gene_mean <- function(a, N, G, K, absolute = FALSE) {
  m <- matrix(if (absolute) abs(a) else a, nrow = N)
  matrix(colMeans(m), nrow = G, ncol = K)
}

#' Accumulate attribution moments
#'
#' Adds a member attribution array and its square to running sums.
#'
#' @return An updated list with s1 and s2, or NULL when accumulation is disabled.
#' @keywords internal
#' @md
#' @noRd
quasar_spread_acc <- function(acc, a) {
  if (is.null(acc)) return(NULL)
  list(s1 = acc$s1 + a, s2 = acc$s2 + a^2)
}

#' Summarize attribution variation among members
#'
#' Computes variation of global effects and average per-sample variation.
#'
#' @return Matrices sd_between and member_sd; unavailable summaries contain NA.
#' @keywords internal
#' @md
#' @noRd
quasar_member_spread <- function(gene_means, acc, M, N, G, K) {
  center <- Reduce(`+`, gene_means) / M
  sd_between <- if (M > 1) {
    ss <- Reduce(`+`, lapply(gene_means, function(g) (g - center)^2))
    sqrt(ss / (M - 1))
  } else matrix(NA_real_, G, K)
  member_sd <- if (!is.null(acc) && M > 1) {
    mu   <- acc$s1 / M
    sdik <- sqrt(pmax((acc$s2 - M * mu^2) / (M - 1), 0))
    matrix(colMeans(matrix(sdik, nrow = N)), nrow = G, ncol = K)
  } else matrix(NA_real_, G, K)
  list(sd_between = sd_between, member_sd = member_sd)
}

#' Scale effects by member disagreement
#'
#' Divides absolute effects by positive finite member standard deviations.
#'
#' @return Agreement ratios, with NA where the denominator is unavailable or zero.
#' @keywords internal
#' @md
#' @noRd
quasar_agreement <- function(effect, member_sd) {
  ifelse(is.finite(member_sd) & member_sd > 0, abs(effect) / member_sd, NA_real_)
}

#' Select genes for local attribution storage
#'
#' Keeps all genes, a requested subset, or the union of top genes per cell
#' type according to the supplied importance matrix.
#'
#' @return A character vector of retained genes.
#' @keywords internal
#' @md
#' @noRd
quasar_select_keep_genes <- function(gene_absmean, genes, keep_genes = "top",
                                     keep_top_genes = 300L) {
  if (!is.character(keep_genes) || !length(keep_genes))
    stop("keep_genes must be 'top', 'all', or a character vector of gene names")

  if (length(keep_genes) == 1L && identical(keep_genes, "all")) return(genes)

  if (length(keep_genes) == 1L && identical(keep_genes, "top")) {
    n_top <- min(as.integer(keep_top_genes), nrow(gene_absmean))
    idx <- unique(unlist(lapply(seq_len(ncol(gene_absmean)), function(k)
      order(-gene_absmean[, k])[seq_len(n_top)]), use.names = FALSE))
    return(genes[sort(idx)])
  }

  selected <- intersect(keep_genes, genes)
  if (!length(selected))
    stop("None of the requested keep_genes are present in the model's gene set")
  selected
}

#' Estimate local attribution storage
#'
#' Calculates the size of a double-precision sample/gene/type/member array.
#'
#' @return The estimated size in mebibytes.
#' @keywords internal
#' @md
#' @noRd
quasar_phi_size_mb <- function(N, G_keep, K, M) {
  N * G_keep * K * M * 8 / 1024^2
}

#' Explain a QUASAR ensemble with expected gradients
#'
#' Estimates gene attributions along paths from sampled training backgrounds to
#' selected samples, using gradients of each ensemble member. Reports global
#' importance, direction of effects, and disagreement among members.
#'
#' @param model A model from \code{\link[=quasar_train]{quasar_train()}} or a fit from \code{\link[=quasar]{quasar()}}.
#' @param bulk_matrix Genes-by-samples expression matrix to explain, on the
#'   training expression scale. NULL uses the background matrix.
#' @param background_matrix Genes-by-samples background matrix. NULL uses
#'   model$background, retained by quasar_train(keep_training_data = TRUE).
#' @param genes Optional gene labels in model input order; defaults to model$genes.
#'   This labels outputs, rather than selecting a subset of input genes.
#' @param celltypes Optional output labels in model cell-type order; defaults to
#'   model$celltypes. Supply one label per output.
#' @param n_explain,n_background Maximum number of explained and background
#'   samples, respectively; each is sampled without replacement.
#' @param n_samples Number of random background/interpolation draws per explained
#'   sample used to approximate expected gradients.
#' @param keep_genes Either "top", "all", or gene names to retain in local
#'   attribution arrays. Global summaries always include all input genes.
#' @param keep_top_genes Number of top genes per cell type whose union is retained
#'   for keep_genes = "top", based on the first member's mean absolute attribution.
#' @param per_sample_sd Compute the mean across samples of the between-member
#'   attribution standard deviation. FALSE leaves member_sd and related
#'   agreement summaries unavailable (NA).
#' @param explain_on Descriptive label stored in settings, usually "bulk" or
#'   "pseudobulk". It does not select the input matrix in this function.
#' @param target Either "distribution" to explain predicted mean, marginal
#'   variance, and negative Beta-marginal KL divergence, or "logits" to explain
#'   the first cell-type logits before softmax.
#' @param chunk_size Number of explained samples processed together.
#' @param seed Optional random seed for R and torch.
#' @param verbose Numeric verbosity; values at least one print progress.
#'
#' @details
#' Expression is aligned to model genes, then transformed using the network's
#' log1p and per-sample range scaling. Attributions are computed in this normalized
#' input space. For distribution targets, Beta marginals match the mean and
#' variance of the extended flexible Dirichlet predictions. The KL target compares
#' an interpolated input with the explained sample's fixed predictive marginal.
#'
#' Positive mean or uncertainty effects indicate increases relative to the
#' sampled backgrounds. They describe model behavior, not causal gene effects.
#' The bootstrap refits are not included in explanation averaging. With one
#' ensemble member, between-member spread and agreement summaries are NA.
#'
#' @return A list identified by quasar_object = "quasar_shap", containing:
#'   \describe{
#'     \item{mean_shap, mean_abs_shap}{Genes-by-cell-types signed and absolute
#'       attribution summaries, averaged across samples and members.}
#'     \item{sd_between, member_sd}{Between-member standard deviation of global
#'       signed means, and the average per-sample between-member standard deviation.}
#'     \item{phi}{Local array: explained samples by retained genes by cell types
#'       by members. Contains negative-KL attributions or logit attributions.}
#'     \item{phi_mean, phi_uncertainty}{Local mean and variance attribution arrays
#'       for distribution targets; NULL for logit targets.}
#'     \item{mean_effect, uncertainty_effect}{Global signed mean and variance
#'       effects, with corresponding _abs, _sd_between, and _member_sd summaries.
#'       These are NA for logit targets.}
#'     \item{per_member_mean, per_member_absmean}{Per-member global summaries;
#'       per_member_mean_effect and per_member_uncertainty_effect provide the
#'       distribution-specific signed summaries.}
#'     \item{ranking}{Long data frame with gene and cell_type, importance,
#'       spread, effect and agreement summaries, retained status, and rank.}
#'     \item{expression}{Normalized explained expression for retained genes,
#'       with samples in rows.}
#'     \item{genes, phi_genes, cell_types, samples}{Full gene labels, retained
#'       gene labels, cell-type labels, and explained sample names.}
#'     \item{explicand_idx, background_idx, settings}{Selected column indices
#'       into the supplied matrices and explanation settings.}
#'   }
#' @seealso \code{\link[=quasar_add_shap]{quasar_add_shap()}}, \code{\link[=quasar_shap_top]{quasar_shap_top()}}, \code{\link[=quasar_shap_local_matrix]{quasar_shap_local_matrix()}}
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
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' explanation <- quasar_shap(
#'   fit, bulk_matrix = fit$bulks$target_norm,
#'   n_explain = 5, n_background = 10, n_samples = 10,
#'   keep_top_genes = 20, seed = 1
#' )
#' quasar_shap_top(explanation)
#' }
#' @importFrom torch autograd_grad torch_digamma torch_lgamma
#' @md
#' @export
quasar_shap <- function(model, bulk_matrix = NULL, background_matrix = NULL,
                        genes = NULL, celltypes = NULL,
                        n_explain = 200L, n_background = 200L, n_samples = 50L,
                        keep_genes = "top", keep_top_genes = 300L,
                        per_sample_sd = TRUE,
                        explain_on = "bulk",
                        target = c("distribution", "logits"), chunk_size = 8L,
                        seed = NULL, verbose = 1) {

  verbose <- as.numeric(verbose)
  target  <- match.arg(target)
  if (!is.null(seed)) { set.seed(seed); torch_manual_seed(seed) }

  model   <- quasar_as_model(model)
  members <- model$members
  M       <- length(members)
  if (M < 1L) stop("model contains no trained members")

  if (is.null(celltypes)) celltypes <- model$celltypes
  if (is.null(genes))     genes     <- model$genes

  if (is.null(background_matrix)) background_matrix <- model$background
  if (is.null(background_matrix))
    stop("No background available: pass background_matrix, or train with keep_training_data = TRUE")
  if (is.null(bulk_matrix)) bulk_matrix <- background_matrix

  bulk_matrix       <- quasar_align_genes(model, bulk_matrix)
  background_matrix <- quasar_align_genes(model, background_matrix)

  X_raw  <- t(bulk_matrix)
  BG_raw <- t(background_matrix)

  n_explain    <- min(as.integer(n_explain),    nrow(X_raw))
  n_background <- min(as.integer(n_background), nrow(BG_raw))
  x_idx  <- sort(sample.int(nrow(X_raw),  n_explain))
  bg_idx <- sort(sample.int(nrow(BG_raw), n_background))
  X_raw  <- X_raw[x_idx,  , drop = FALSE]
  BG_raw <- BG_raw[bg_idx, , drop = FALSE]

  proto <- members[[1]]$net
  dev   <- proto$parameters[[1]]$device
  N <- nrow(X_raw); G <- ncol(X_raw)
  K <- proto$outputdim

  out_names <- celltypes
  if (is.null(genes)) genes <- paste0("gene_", seq_len(G))
  if (length(genes) != G) stop("Length of `genes` does not match the network input dimension")

  sample_names <- rownames(X_raw)
  if (is.null(sample_names)) sample_names <- paste0("sample_", x_idx)

  X_t  <- quasar_norm_per_batch(torch_tensor(X_raw,  dtype = torch_float32(), device = dev))
  BG_t <- quasar_norm_per_batch(torch_tensor(BG_raw, dtype = torch_float32(), device = dev))

  X_norm <- as.matrix(X_t$cpu())
  dimnames(X_norm) <- list(sample_names, genes)

  quasar_say(verbose,
             "SHAP (expected gradients): %d explicands x %d genes x %d outputs x %d members",
             N, G, K, M)
  quasar_say(verbose, "engine=torch | target=%s | background=%d | n=%d draws",
             if (target == "distribution") "distribution (mean, Var_k, Beta-KL)" else "logits",
             n_background, n_samples)

  start_time   <- Sys.time()
  draw         <- quasar_status_block()
  gene_mean    <- vector("list", M)
  gene_absmean <- vector("list", M)
  phi_full     <- NULL
  keep_idx     <- NULL
  phi_genes    <- character(0)
  eff_mean <- eff_unc <- eff_mean_abs <- eff_unc_abs <- vector("list", M)
  phi_mean_full <- phi_unc_full <- NULL
  quasar_new_acc  <- function() if (isTRUE(per_sample_sd) && M > 1)
                           list(s1 = array(0, dim = c(N, G, K)), s2 = array(0, dim = c(N, G, K))) else NULL
  acc_phi  <- quasar_new_acc()
  acc_mean <- acc_unc <- if (target == "distribution") quasar_new_acc() else NULL

  for (m in seq_len(M)) {
    net <- members[[m]]$net
    quasar_on_chunk <- function(b, nb) {
      if (verbose < 1) return(invisible(NULL))
      percent <- 100 * ((m - 1) + b / nb) / M
      draw(c(
        sprintf("%s %5.1f%%  member %d/%d  chunk %d/%d",
                quasar_progress_bar(percent), percent, m, M, b, nb),
        sprintf("%sElapsed%s: %s", quasar_colors$label, quasar_colors$reset,
                quasar_elapsed(start_time))
      ))
    }

    if (target == "distribution") {
      maps  <- quasar_expgrad_distribution(quasar_member_predictor(members[[m]]), X_t, BG_t,
                                           n_samples, chunk_size, quasar_on_chunk)
      phi_m <- maps$kl
      eff_mean[[m]] <- quasar_gene_mean(maps$mean, N, G, K)
      eff_unc[[m]]  <- quasar_gene_mean(maps$uncertainty, N, G, K)
      eff_mean_abs[[m]] <- quasar_gene_mean(maps$mean, N, G, K, absolute = TRUE)
      eff_unc_abs[[m]]  <- quasar_gene_mean(maps$uncertainty, N, G, K, absolute = TRUE)
    } else {
      phi_m <- quasar_expgrad_logits(net, X_t, BG_t, n_samples, chunk_size, quasar_on_chunk)
    }

    gene_mean[[m]]    <- quasar_gene_mean(phi_m, N, G, K, absolute = FALSE)
    gene_absmean[[m]] <- quasar_gene_mean(phi_m, N, G, K, absolute = TRUE)

    if (is.null(phi_full)) {
      phi_genes <- quasar_select_keep_genes(gene_absmean[[1]], genes,
                                            keep_genes, keep_top_genes)
      keep_idx  <- match(phi_genes, genes)
      size_mb   <- quasar_phi_size_mb(N, length(keep_idx), K, M)
      quasar_say(verbose, "Retaining per-sample SHAP for %d gene(s), about %.0f MB.",
                 length(keep_idx), size_mb)
      if (size_mb > 4096)
        warning(sprintf("Per-sample SHAP will need roughly %.1f GB. Lower keep_top_genes or n_explain.",
                        size_mb / 1024))
      phi_full <- array(0, dim = c(N, length(keep_idx), K, M))
      if (target == "distribution")
        phi_mean_full <- phi_unc_full <- array(0, dim = c(N, length(keep_idx), K, M))
    }

    phi_full[, , , m] <- phi_m[, keep_idx, , drop = FALSE]
    if (target == "distribution") {
      phi_mean_full[, , , m] <- maps$mean[, keep_idx, , drop = FALSE]
      phi_unc_full[, , , m]  <- maps$uncertainty[, keep_idx, , drop = FALSE]
      acc_mean <- quasar_spread_acc(acc_mean, maps$mean)
      acc_unc  <- quasar_spread_acc(acc_unc, maps$uncertainty)
      rm(maps)
    }
    acc_phi <- quasar_spread_acc(acc_phi, phi_m)
    rm(phi_m); gc(verbose = FALSE)
  }

  mean_shap     <- Reduce(`+`, gene_mean) / M
  mean_abs_shap <- Reduce(`+`, gene_absmean) / M

  spread     <- quasar_member_spread(gene_mean, acc_phi, M, N, G, K)
  sd_between <- spread$sd_between
  member_sd  <- spread$member_sd
  rm(acc_phi)

  na_gk <- matrix(NA_real_, G, K)
  mean_effect_sd_between <- mean_effect_member_sd <- na_gk
  uncertainty_effect_sd_between <- uncertainty_effect_member_sd <- na_gk
  if (target == "distribution") {
    spread_mean <- quasar_member_spread(eff_mean, acc_mean, M, N, G, K)
    spread_unc  <- quasar_member_spread(eff_unc, acc_unc, M, N, G, K)
    mean_effect_sd_between        <- spread_mean$sd_between
    mean_effect_member_sd         <- spread_mean$member_sd
    uncertainty_effect_sd_between <- spread_unc$sd_between
    uncertainty_effect_member_sd  <- spread_unc$member_sd
    rm(acc_mean, acc_unc)
  }

  if (M == 1L)
    quasar_say(verbose, "Single member: sd_between / member_sd / agreement are NA.")

  for (nm in c("mean_shap", "mean_abs_shap", "sd_between", "member_sd",
               "mean_effect_sd_between", "mean_effect_member_sd",
               "uncertainty_effect_sd_between", "uncertainty_effect_member_sd"))
    assign(nm, `dimnames<-`(get(nm), list(genes, out_names)))
  gene_mean    <- lapply(gene_mean,    function(g) `dimnames<-`(g, list(genes, out_names)))
  gene_absmean <- lapply(gene_absmean, function(g) `dimnames<-`(g, list(genes, out_names)))

  dimnames(phi_full) <- list(sample_names, phi_genes, out_names, names(members))
  expression <- X_norm[, keep_idx, drop = FALSE]

  mean_effect <- uncertainty_effect <- mean_effect_abs <- uncertainty_effect_abs <-
    matrix(NA_real_, G, K, dimnames = list(genes, out_names))
  per_member_mean_effect <- per_member_uncertainty_effect <- NULL
  if (target == "distribution") {
    mean_effect[]        <- Reduce(`+`, eff_mean) / M
    uncertainty_effect[] <- Reduce(`+`, eff_unc) / M
    mean_effect_abs[]        <- Reduce(`+`, eff_mean_abs) / M
    uncertainty_effect_abs[] <- Reduce(`+`, eff_unc_abs) / M
    per_member_mean_effect        <- lapply(eff_mean, function(g) `dimnames<-`(g, list(genes, out_names)))
    per_member_uncertainty_effect <- lapply(eff_unc,  function(g) `dimnames<-`(g, list(genes, out_names)))
    dimnames(phi_mean_full) <- dimnames(phi_unc_full) <- dimnames(phi_full)
  }

  ranking <- do.call(rbind, lapply(seq_len(K), function(k) {
    df <- data.frame(gene = genes, cell_type = out_names[[k]],
                     mean_shap     = mean_shap[, k],
                     mean_abs_shap = mean_abs_shap[, k],
                     sd_between    = sd_between[, k],
                     member_sd     = member_sd[, k],
                     mean_effect        = mean_effect[, k],
                     mean_effect_abs    = mean_effect_abs[, k],
                     mean_effect_sd_between = mean_effect_sd_between[, k],
                     mean_effect_member_sd  = mean_effect_member_sd[, k],
                     uncertainty_effect = uncertainty_effect[, k],
                     uncertainty_effect_abs = uncertainty_effect_abs[, k],
                     uncertainty_effect_sd_between = uncertainty_effect_sd_between[, k],
                     uncertainty_effect_member_sd  = uncertainty_effect_member_sd[, k],
                     stringsAsFactors = FALSE)
    df$agreement <- quasar_agreement(df$mean_shap, df$member_sd)
    df$mean_effect_agreement <- quasar_agreement(df$mean_effect, df$mean_effect_member_sd)
    df$uncertainty_effect_agreement <- quasar_agreement(df$uncertainty_effect,
                                                        df$uncertainty_effect_member_sd)
    df$retained <- df$gene %in% phi_genes
    df <- df[order(-df$mean_abs_shap), ]
    df$rank <- seq_len(nrow(df))
    rownames(df) <- NULL
    df
  }))

  if (verbose >= 1) quasar_rule("SHAP complete", quasar_elapsed(start_time))

  list(
    quasar_object      = "quasar_shap",
    mean_shap          = mean_shap,
    mean_abs_shap      = mean_abs_shap,
    sd_between         = sd_between,
    member_sd          = member_sd,
    per_member_mean    = gene_mean,
    per_member_absmean = gene_absmean,
    phi                = phi_full,
    phi_mean           = phi_mean_full,
    phi_uncertainty    = phi_unc_full,
    mean_effect        = mean_effect,
    mean_effect_abs    = mean_effect_abs,
    mean_effect_sd_between = mean_effect_sd_between,
    mean_effect_member_sd  = mean_effect_member_sd,
    per_member_mean_effect = per_member_mean_effect,
    uncertainty_effect = uncertainty_effect,
    uncertainty_effect_abs = uncertainty_effect_abs,
    uncertainty_effect_sd_between = uncertainty_effect_sd_between,
    uncertainty_effect_member_sd  = uncertainty_effect_member_sd,
    per_member_uncertainty_effect = per_member_uncertainty_effect,
    phi_genes          = phi_genes,
    expression         = expression,
    ranking            = ranking,
    genes              = genes,
    cell_types         = out_names,
    samples            = sample_names,
    explicand_idx      = x_idx,
    background_idx     = bg_idx,
    settings = list(engine = "torch", target = target,
                    n_explain = N,
                    n_background = n_background, n_samples = n_samples,
                    n_members = M, explain_on = explain_on,
                    keep_genes = keep_genes, keep_top_genes = keep_top_genes)
  )
}

#' Recognize a QUASAR explanation object
#'
#' Checks the quasar_object marker of a list.
#'
#' @return A logical scalar.
#' @keywords internal
#' @md
#' @noRd
quasar_is_shap <- function(x) {
  is.list(x) && identical(x[["quasar_object"]], "quasar_shap")
}

#' Extract a QUASAR explanation
#'
#' Accepts an explanation directly or extracts the shap field of a fit.
#'
#' @return An explanation list, or an error for unsupported inputs.
#' @keywords internal
#' @md
#' @noRd
quasar_shap_object <- function(x) {
  if (quasar_is_shap(x)) return(x)
  if (is.list(x) && quasar_is_shap(x[["shap"]])) return(x[["shap"]])
  stop("Pass either a quasar_shap result or a QUASAR fit containing fit$shap")
}

#' Print an ensemble explanation summary
#'
#' Prints settings and the top genes for each cell type. For distribution
#' targets, also prints the signs of mean and uncertainty effects.
#'
#' @param shap_res A result from \code{\link[=quasar_shap]{quasar_shap()}} or a QUASAR fit with a shap element.
#' @param top Maximum number of genes printed per cell type.
#' @return The explanation object, invisibly.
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
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' explanation <- quasar_shap(
#'   fit, bulk_matrix = fit$bulks$target_norm,
#'   n_explain = 5, n_background = 10, n_samples = 10,
#'   keep_top_genes = 20, seed = 1
#' )
#' quasar_print_shap(explanation)
#' }
#' @md
#' @export
quasar_print_shap <- function(shap_res, top = 10) {
  shap_res <- quasar_shap_object(shap_res)
  s <- shap_res$settings
  cat(sprintf("QUASAR ensemble SHAP  (%s / %s)\n", s$engine, s$target))
  cat(sprintf("  %d explicands, %d genes, %d cell types, %d members\n",
              s$n_explain, length(shap_res$genes),
              length(shap_res$cell_types), s$n_members))
  cat(sprintf("  per-sample retained: %d gene(s)\n", length(shap_res$phi_genes)))
  dist <- identical(s$target, "distribution")
  cat(if (dist) "\nTop genes by importance (Beta-KL); (mean, uncertainty) direction: + raises, - lowers\n"
      else "\nTop genes by ensemble importance:\n")
  quasar_sign_label <- function(v) ifelse(!is.finite(v), "?", ifelse(v > 0, "+", ifelse(v < 0, "-", "0")))
  for (ct in shap_res$cell_types) {
    sub <- head(shap_res$ranking[shap_res$ranking$cell_type == ct, , drop = FALSE], top)
    lab <- if (dist) sprintf("%s(%s,%s)", sub$gene, quasar_sign_label(sub$mean_effect), quasar_sign_label(sub$uncertainty_effect)) else sub$gene
    cat(sprintf("  %s: %s\n", ct, paste(lab, collapse = ", ")))
  }
  invisible(shap_res)
}

#' Retrieve the most important gene attributions
#'
#' Orders the ranking table by decreasing mean absolute attribution.
#'
#' @param shap_res A result from \code{\link[=quasar_shap]{quasar_shap()}} or a QUASAR fit with a shap element.
#' @param cell_type Optional cell-type names to include; NULL includes all.
#' @param top Maximum number of rows returned across the selected cell types.
#' @return A data frame containing the highest-ranked gene/cell-type pairs.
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
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' explanation <- quasar_shap(
#'   fit, bulk_matrix = fit$bulks$target_norm,
#'   n_explain = 5, n_background = 10, n_samples = 10,
#'   keep_top_genes = 20, seed = 1
#' )
#' quasar_shap_top(explanation, top = 10)
#' }
#' @md
#' @export
quasar_shap_top <- function(shap_res, cell_type = NULL, top = 20) {
  shap_res <- quasar_shap_object(shap_res)
  df <- shap_res$ranking
  if (!is.null(cell_type)) df <- df[df$cell_type %in% cell_type, , drop = FALSE]
  head(df[order(-df$mean_abs_shap), ], top)
}

#' Retrieve gene attributions with low ensemble agreement
#'
#' Ranks gene/cell-type pairs by increasing absolute mean effect divided by
#' mean per-sample member standard deviation. Non-finite ratios are excluded.
#'
#' @param shap_res A result from \code{\link[=quasar_shap]{quasar_shap()}} or a QUASAR fit with a shap element.
#' @param cell_type Optional cell-type names to include; NULL includes all.
#' @param top Maximum number of rows returned across the selected cell types.
#' @param map Attribution summary: "kl" for the primary explanation map, "mean"
#'   for proportion effects, or "uncertainty" for variance effects. The latter
#'   two require distribution-target explanations.
#' @return A data frame of gene/cell-type pairs with the smallest finite agreement
#'   ratios. May be empty when between-member spread is unavailable.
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
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' explanation <- quasar_shap(
#'   fit, bulk_matrix = fit$bulks$target_norm,
#'   n_explain = 5, n_background = 10, n_samples = 10,
#'   keep_top_genes = 20, seed = 1
#' )
#' quasar_shap_disagreement(explanation, map = "mean", top = 10)
#' }
#' @md
#' @export
quasar_shap_disagreement <- function(shap_res, cell_type = NULL, top = 20,
                                     map = c("kl", "mean", "uncertainty")) {
  shap_res <- quasar_shap_object(shap_res)
  map <- match.arg(map)
  col <- switch(map, kl = "agreement", mean = "mean_effect_agreement",
                uncertainty = "uncertainty_effect_agreement")
  df <- shap_res$ranking
  if (!is.null(cell_type)) df <- df[df$cell_type %in% cell_type, , drop = FALSE]
  df <- df[is.finite(df[[col]]), , drop = FALSE]
  head(df[order(df[[col]]), ], top)
}

#' Extract local gene attributions across ensemble members
#'
#' Selects one explained sample and one cell type from the stored local maps.
#'
#' @param shap_res A result from \code{\link[=quasar_shap]{quasar_shap()}} or a QUASAR fit with a shap element.
#' @param sample Sample name or one-based index within the explained samples.
#' @param cell_type One cell-type name.
#' @param map "kl" selects the primary map (negative KL or logits, according to
#'   the explanation target); "mean" and "uncertainty" select distribution maps.
#' @return A retained-genes-by-members numeric matrix.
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
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' explanation <- quasar_shap(
#'   fit, bulk_matrix = fit$bulks$target_norm,
#'   n_explain = 5, n_background = 10, n_samples = 10,
#'   keep_top_genes = 20, seed = 1
#' )
#' quasar_shap_local_matrix(explanation, sample = 1,
#'                          cell_type = explanation$cell_types[1], map = "mean")
#' }
#' @md
#' @export
quasar_shap_local_matrix <- function(shap_res, sample, cell_type, map = c("kl", "mean", "uncertainty")) {
  shap_res <- quasar_shap_object(shap_res)
  map <- match.arg(map)
  arr <- switch(map, kl = shap_res$phi, mean = shap_res$phi_mean, uncertainty = shap_res$phi_uncertainty)
  if (is.null(arr)) stop("map '", map, "' is only available for target = 'distribution'")
  k <- match(cell_type, shap_res$cell_types)
  if (is.na(k)) stop("Unknown cell type: ", cell_type)
  i <- quasar_shap_sample_index(shap_res, sample)
  matrix(arr[i, , k, , drop = FALSE],
         nrow = length(shap_res$phi_genes),
         ncol = shap_res$settings$n_members,
         dimnames = list(shap_res$phi_genes, dimnames(shap_res$phi)[[4]]))
}

#' Resolve an explained sample index
#'
#' Matches a name or validates a one-based index within the stored samples.
#'
#' @return One integer sample index.
#' @keywords internal
#' @md
#' @noRd
quasar_shap_sample_index <- function(shap_res, sample) {
  sample_names <- dimnames(shap_res$phi)[[1]]
  if (is.null(sample_names)) stop("This SHAP result carries no sample names")
  if (is.numeric(sample)) {
    idx <- as.integer(sample)
    if (length(idx) != 1L || idx < 1L || idx > length(sample_names))
      stop("Numeric sample is outside the stored SHAP sample range")
    return(idx)
  }
  idx <- match(sample, sample_names)
  if (is.na(idx)) stop("Unknown sample: ", sample)
  idx
}

#' Add expected-gradient explanations to a QUASAR fit
#'
#' Uses the normalized target or training matrices stored in an existing fit and
#' attaches the result of \code{\link[=quasar_shap]{quasar_shap()}} without retraining the ensemble.
#'
#' @param fit Result of \code{\link[=quasar]{quasar()}} containing model and bulks.
#' @param explain_on Explain "bulk" target samples or "pseudobulk" training
#'   samples. The normalized training pseudobulks provide the background.
#' @inheritParams quasar_shap
#' @return The fit list with its shap element replaced by the explanation result.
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
#'
#' # QUASAR simulates training pseudobulks from sc_ref internally.
#' fit <- quasar(
#'   bulk_e = bulk, ref = sc_ref,
#'   ct_name = "cell_type", patient_id_column = "donor_id",
#'   seed_num = 1
#' )
#' fit <- quasar_add_shap(fit, n_explain = 5, n_background = 10,
#'                        n_samples = 10, keep_top_genes = 20, seed = 1)
#' quasar_print_shap(fit)
#' }
#' @md
#' @export
quasar_add_shap <- function(fit, explain_on = c("bulk", "pseudobulk"),
                            n_explain = 200L, n_background = 200L, n_samples = 50L,
                            keep_genes = "top", keep_top_genes = 300L,
                            target = c("distribution", "logits"),
                            seed = NULL, verbose = 1) {

  explain_on <- match.arg(explain_on)
  target     <- match.arg(target)

  model <- quasar_as_model(fit)
  if (is.null(fit$bulks))
    stop("fit$bulks is unavailable; call quasar_shap() directly with explicit matrices")

  fit$shap <- quasar_shap(
    model,
    bulk_matrix = if (explain_on == "bulk") fit$bulks$target_norm
                  else fit$bulks$pseudobulk_norm,
    background_matrix = fit$bulks$pseudobulk_norm,
    n_explain = n_explain, n_background = n_background, n_samples = n_samples,
    keep_genes = keep_genes, keep_top_genes = keep_top_genes,
    explain_on = explain_on, target = target, seed = seed, verbose = verbose
  )
  fit
}
