
# Draws from the extended flexible Dirichlet; par holds the per-sample (a, tau, w) blocks of the network head.
#' Sample extended flexible Dirichlet compositions
#'
#' Selects one scenario per sample and draws normalized gamma values from
#' the corresponding concentration parameters.
#'
#' @return A samples-by-cell-types matrix of compositions.
#' @keywords internal
#' @md
#' @noRd
quasar_efd_sample <- function(par, eps = 1e-9) {

  k   <- ncol(par) %/% 3L
  n   <- nrow(par)
  a   <- par[, seq_len(k), drop = FALSE]
  tau <- par[, k + seq_len(k), drop = FALSE]
  w   <- par[, 2L * k + seq_len(k), drop = FALSE]
  j   <- pmin(rowSums(matrixStats::rowCumsums(w) < runif(n)) + 1L, k)

  idx        <- cbind(seq_len(n), j)
  shape      <- a
  shape[idx] <- shape[idx] + tau[idx]

  g <- pmax(matrix(rgamma(n * k, shape = pmax(as.vector(shape), eps), rate = 1), n, k), eps)

  g / rowSums(g)
}


#' Extract predictive mixture parameters
#'
#' Runs a network on pseudobulks without gradients and returns its extended
#' flexible Dirichlet parameters.
#'
#' @return A matrix with a, tau, and w column blocks.
#' @keywords internal
#' @md
#' @noRd
quasar_bootstrap_params <- function(net, pseudobulk) {

  dev <- net$parameters[[1]]$device
  x   <- torch_tensor(t(as.matrix(pseudobulk)), dtype = torch_float32(), device = dev)

  net$eval()
  on.exit(net$train(), add = TRUE)

  out <- with_no_grad(net(x))

  as.matrix(out$efd$detach()$cpu())
}


#' Simulate bootstrap training compositions
#'
#' Extracts network parameters and samples new training proportions.
#'
#' @return A samples-by-cell-types composition matrix.
#' @keywords internal
#' @md
#' @noRd
quasar_simulate_targets <- function(net, pseudobulk) {

  quasar_efd_sample(quasar_bootstrap_params(net, pseudobulk))
}


#' Clone nested torch state
#'
#' Recursively clones detached tensors in lists while preserving list names
#' and other values.
#'
#' @return A cloned state object.
#' @keywords internal
#' @md
#' @noRd
quasar_clone_tree <- function(x) {

  if (inherits(x, "torch_tensor")) {
    return(x$detach()$clone())
  }

  if (is.list(x)) {
    y <- lapply(x, quasar_clone_tree)
    attributes(y) <- attributes(x)
    return(y)
  }

  x
}


#' Refit a member on simulated targets
#'
#' Resumes a saved member checkpoint for the remaining iterations using
#' compositions drawn from the fitted member.
#'
#' @return A refitted member list. Missing checkpoint information raises an error.
#' @keywords internal
#' @md
#' @noRd
quasar_refit_member <- function(member, pseudobulk, verbose = 1) {

  if (is.null(member$checkpoint_state)) {
    stop("No checkpoint found. Train with retrain_fraction > 0 first.")
  }

  args <- member$train_args
  if (is.null(args)) {
    stop("Stored training arguments are unavailable")
  }

  proportions_new <- quasar_simulate_targets(member$net, pseudobulk)

  args$step_offset      <- member$checkpoint_step
  args$retrain_fraction <- member$retrain_fraction
  args$save_checkpoint  <- FALSE
  args$init_state       <- member$checkpoint_state
  args$init_opt_state   <- quasar_clone_tree(member$checkpoint_opt_state)
  args$init_ema_state   <- quasar_clone_tree(member$checkpoint_ema_state)
  args$init_sf_state    <- member$checkpoint_sf_state
  args$device           <- member$device
  args$verbose          <- verbose
  args$status_label     <- paste(args$status_label, "refit")

  do.call(quasar_fit_member, c(list(pseudobulk = pseudobulk, proportions = proportions_new), args))
}


#' Assemble a QUASAR model object
#'
#' Collects trained members, bootstrap refits, feature labels, settings, and
#' optional training backgrounds.
#'
#' @return A list tagged with quasar_object = "quasar_model".
#' @keywords internal
#' @md
#' @noRd
quasar_model <- function(members,
                         members_retrained = list(),
                         celltypes,
                         genes,
                         uncertainty = TRUE,
                         retrain_fraction = 0.30,
                         ci = 0.95,
                         n_sim = 4000L,
                         schedule = NULL,
                         train_args = list(),
                         device = NULL,
                         background = NULL) {

  list(
    quasar_object     = "quasar_model",
    members           = members,
    members_retrained = members_retrained,
    celltypes         = celltypes,
    genes             = genes,
    n_members         = length(members),
    uncertainty       = isTRUE(uncertainty),
    retrain_fraction  = retrain_fraction,
    ci                = ci,
    n_sim             = n_sim,
    schedule          = schedule,
    train_args        = train_args,
    device            = device,
    background        = background
  )
}


#' Recognize a QUASAR model object
#'
#' Checks the quasar_object marker of a list.
#'
#' @return A logical scalar.
#' @keywords internal
#' @md
#' @noRd
quasar_is_model <- function(x) {

  is.list(x) && identical(x[["quasar_object"]], "quasar_model")
}


#' Extract a QUASAR model
#'
#' Accepts a model directly or extracts the model field from a fit.
#'
#' @return A QUASAR model list, or an error for unsupported inputs.
#' @keywords internal
#' @md
#' @noRd
quasar_as_model <- function(object) {

  if (quasar_is_model(object)) {
    return(object)
  }

  if (is.list(object) && quasar_is_model(object[["model"]])) {
    return(object[["model"]])
  }

  stop("Expected a quasar_model (from quasar_train) or the result of quasar()")
}


#' Print a QUASAR model summary
#'
#' Prints ensemble size, gene and cell-type counts, training schedule, adaptation
#' settings, and uncertainty settings.
#'
#' @param model A model from \code{\link[=quasar_train]{quasar_train()}} or a fit from \code{\link[=quasar]{quasar()}}.
#' @return The model, invisibly.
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
#' quasar_print_model(fit)
#' }
#' @md
#' @export
quasar_print_model <- function(model) {

  model <- quasar_as_model(model)
  ta    <- model$train_args

  cat("QUASAR model\n")
  cat(sprintf("  %d ensemble member(s), %d bootstrap refit(s)\n",
              model$n_members, length(model$members_retrained)))
  cat(sprintf("  %d genes, %d cell types\n", length(model$genes), length(model$celltypes)))
  cat(sprintf("  cell types: %s\n", paste(model$celltypes, collapse = ", ")))

  if (!is.null(model$schedule)) {
    cat(sprintf("  schedule: %s, %d iterations\n", model$schedule$mode, model$schedule$n_steps))
  }

  if (isTRUE(ta$use_mixup)) {
    cat(sprintf("  dual mixing consistency with real bulks: real share ~ U(%.2f, %.2f) with alignment, U(%.2f, %.2f) without, from %.0f%% of training\n",
                ta$mixup_lambda_on[[1]], ta$mixup_lambda_on[[2]], ta$mixup_lambda_off[[1]], ta$mixup_lambda_off[[2]],
                100 * ta$mixup_warmup))
    cat(sprintf("  alignment: %s\n", if (!isTRUE(ta$alignment)) "off" else
                  sprintf("squared OT chain weight %g, on only for homogeneous cohorts (cohort shift similarity >= %.2f)",
                          ta$ot_weight, ta$mixup_heterogeneity_threshold)))
    gates <- vapply(model$members, function(m) if (is.null(m$gate_open)) NA else m$gate_open, logical(1))
    if (any(!is.na(gates))) {
      cat(sprintf("  gate decision per member: %s\n", paste(ifelse(gates, "ON", "OFF"), collapse = ", ")))
    }
    if (!is.null(ta$mixup_ema_warmup_decay)) {
      cat(sprintf("  EMA teacher decay: %.3f during the warm-up, %.3f afterwards\n", ta$mixup_ema_warmup_decay, ta$mixup_ema_decay))
    }
  }

  cat(sprintf("  optimizer: Adam in the warm-up (%.0f%% of training), Schedule-Free AdamW afterwards (prediction = its average)\n",
              100 * ta$mixup_warmup))

  cat(sprintf("  uncertainty: %s\n", model$uncertainty))

  invisible(model)
}


#' Align prediction expression to model genes
#'
#' Reorders named genes and checks feature counts for unnamed inputs.
#'
#' @return A dense genes-by-samples matrix in model order.
#' @keywords internal
#' @md
#' @noRd
quasar_align_genes <- function(model, bulk_matrix) {

  bulk_matrix <- as.matrix(bulk_matrix)

  if (is.null(model$genes)) {
    return(bulk_matrix)
  }

  if (is.null(rownames(bulk_matrix))) {
    if (nrow(bulk_matrix) != length(model$genes)) {
      stop("bulk_matrix has no rownames and its row count does not match the model")
    }
    return(bulk_matrix)
  }

  absent <- setdiff(model$genes, rownames(bulk_matrix))
  if (length(absent)) {
    stop(sprintf("bulk_matrix is missing %d gene(s) required by the model, e.g. %s",
                 length(absent), paste(head(absent, 5), collapse = ", ")))
  }

  bulk_matrix[model$genes, , drop = FALSE]
}


#' Validate ensemble architecture definitions
#'
#' Requires named architectures with encoder, predictor, and matching dropout
#' vectors.
#'
#' @return The architecture list invisibly, or an error.
#' @keywords internal
#' @md
#' @noRd
quasar_validate_architectures <- function(architectures) {

  if (!is.list(architectures) || length(architectures) < 1L ||
      is.null(names(architectures)) || any(names(architectures) == "")) {
    stop("architectures must be a named list, e.g. list(m512 = list(encoder = c(512, 256), ",
         "predictor = c(128, 64), dropout = c(0, 0, 0, 0)))")
  }

  for (arch in names(architectures)) {

    def <- architectures[[arch]]

    if (!is.list(def) || !all(c("encoder", "predictor", "dropout") %in% names(def))) {
      stop(sprintf("architecture '%s' must be a list with elements encoder, predictor and dropout", arch))
    }
    if (length(def$encoder) < 1L || length(def$predictor) < 1L) {
      stop(sprintf("architecture '%s' needs at least one encoder and one predictor layer", arch))
    }

    n_layers <- length(def$encoder) + length(def$predictor)
    if (length(def$dropout) != n_layers) {
      stop(sprintf("architecture '%s': dropout needs one value per encoder and predictor layer (%d values, got %d)",
                   arch, n_layers, length(def$dropout)))
    }
  }

  invisible(architectures)
}


#' Split encoder and predictor settings
#'
#' Separates the combined dropout vector at the last encoder layer.
#'
#' @return A list of encoder and predictor widths and dropout vectors.
#' @keywords internal
#' @md
#' @noRd
quasar_split_architecture <- function(def) {

  n_enc <- length(def$encoder)

  list(encoder_dims       = def$encoder,
       encoder_dropouts   = def$dropout[seq_len(n_enc)],
       predictor_dims     = def$predictor,
       predictor_dropouts = def$dropout[n_enc + seq_along(def$predictor)])
}


#' Train a QUASAR ensemble
#'
#' Fits neural networks to pseudobulk expression and known cell-type proportions,
#' optionally adapting to unlabeled target expression with dual MixUp.
#'
#' @param pseudobulk Numeric genes-by-samples training expression matrix. Row
#'   names identify genes. Supply the same expression scale used for prediction;
#'   \code{\link[=quasar_normalize_bulks]{quasar_normalize_bulks()}} can prepare training and target matrices together.
#' @param ground_truth Numeric samples-by-cell-types matrix in the same sample
#'   order as the columns of pseudobulk. Columns name the cell types. A transposed
#'   matrix is accepted when its dimensions unambiguously identify the orientation.
#'   Rows must have positive mass and are normalized to sum to one during training.
#' @param n_steps Positive number of training iterations per member. Ignored when
#'   n_epochs is supplied.
#' @param n_epochs Optional positive number of epochs. Sets the iteration count
#'   to n_epochs times ceiling(number of training samples / batch_size).
#' @param n_ensemble Number of independently initialized members per architecture.
#' @param architectures Named list of architectures. Each entry contains encoder
#'   and predictor vectors of hidden-layer widths and a dropout vector with one
#'   probability per encoder and predictor layer, in that order.
#' @param retrain_fraction Fraction of training reserved for bootstrap refitting,
#'   in [0, 1). With more than one member per architecture and a positive fraction,
#'   each member is refitted from its saved checkpoint using simulated targets.
#' @param ci Nominal interval coverage, between zero and one, stored for prediction.
#' @param n_sim Number of Monte Carlo predictive draws stored as the prediction
#'   default.
#' @param batch_size Training batch size, at least two.
#' @param shuffle_buffer Positive buffer size for sampling in iteration mode.
#'   Epoch mode instead traverses shuffled sample permutations.
#' @param lr Learning rate for the optimizer.
#' @param log_every Number of iterations between progress updates.
#' @param device A torch device or device string such as "cpu" or "cuda".
#'   NULL selects CUDA when available, otherwise CPU.
#' @param seed Optional seed for R and torch; member seeds are derived from it.
#' @param verbose Numeric verbosity; values at least one print progress.
#' @param keep_training_data Keep pseudobulk in the model's background field for
#'   later expected-gradient explanations.
#' @param target_unlabeled Optional genes-by-samples target matrix for adaptation.
#'   Gene names are aligned to pseudobulk; all training genes must be present.
#'   No target proportions are used in training.
#' @param mixup_lambda_on,mixup_lambda_off Two-element vectors bounding the target
#'   share in a mixed input when alignment is active or inactive, respectively.
#' @param mixup_lambdas Three nonnegative consistency weights for warm-up, mixing,
#'   and the final training phase. The first must be zero. NULL uses c(0, 15, 10).
#' @param mixup_warmup Fraction of training before mixing starts. Must be
#'   nonnegative and smaller than 1 - retrain_fraction.
#' @param mixup_ema_decay,mixup_ema_warmup_decay Exponential moving-average teacher
#'   decay after and during warm-up, respectively, each in [0, 1).
#' @param ot_weight Nonnegative weight of the squared grand-mean embedding
#'   alignment loss along the source/mixed/target chain.
#' @param precision_weight Nonnegative penalty weight on the shared precision of
#'   the extended flexible Dirichlet head.
#' @param alignment Enable cohort-gated embedding alignment when target data are
#'   supplied and ot_weight is positive.
#' @param mixup_target Either "student" (default), using the student's target
#'   predictions, or "teacher", using the moving-average teacher predictions.
#' @param mixup_heterogeneity_threshold Cohort shift-similarity threshold for
#'   enabling alignment. The decision is made once after warm-up. Cohorts with
#'   fewer than three target samples are assigned similarity one.
#'
#' @details
#' Inputs are converted to dense matrices. Ground-truth rows must already match
#' pseudobulk columns; training does not reorder them by sample name. Each network
#' clamps expression to nonnegative values, applies log1p, and scales each sample
#' by its range. The proportion mean is trained with a KL loss. An extended
#' flexible Dirichlet head learns uncertainty with a separate gradient path.
#'
#' Training uses Adam during warm-up and a schedule-free AdamW update afterwards.
#' Bootstrap refits estimate an additional component of epistemic uncertainty.
#' Total ensemble size is n_ensemble times the number of architectures.
#'
#' @return A list identified by quasar_object = "quasar_model", containing
#'   members, members_retrained, celltypes, genes, n_members, uncertainty,
#'   retrain_fraction, ci, n_sim, schedule, train_args, device, and background.
#'   Each member contains its network, optimization state, loss histories, and
#'   checkpoint information. Use \code{\link[=quasar_predict]{quasar_predict()}} to obtain proportions and
#'   intervals, and \code{\link[=quasar_shap]{quasar_shap()}} to explain the trained ensemble.
#' @seealso \code{\link[=quasar]{quasar()}}, \code{\link[=quasar_normalize_bulks]{quasar_normalize_bulks()}}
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
#' # For the lower-level training API, simulate training data from sc_ref.
#' training <- quasar_sim_bulk(
#'   sc_ref, cell_type_column = "cell_type", patient_id_column = "donor_id",
#'   seet = 1
#' )
#' norm <- quasar_normalize_bulks(training$bulk_expression_profiles, bulk)
#' model <- quasar_train(
#'   pseudobulk = norm$pseudobulk_norm,
#'   ground_truth = training$ground_truth_proportions,
#'   target_unlabeled = norm$target_norm, seed = 1
#' )
#' quasar_print_model(model)
#' }
#' @importFrom stats rchisq qnorm qt
#' @md
#' @export
quasar_train <- function(pseudobulk,
                         ground_truth,
                         n_steps = 7500L,
                         n_epochs = NULL,
                         n_ensemble = 5L,
                         architectures = list(m512 = list(encoder   = c(512, 256),
                                                          predictor = c(128, 64),
                                                          dropout   = c(0, 0, 0, 0))),
                         retrain_fraction = 0.30,
                         ci = 0.95,
                         n_sim = 4000L,
                         batch_size = 64L,
                         shuffle_buffer = 1000L,
                         lr = 1e-4,
                         log_every = 25L,
                         device = NULL,
                         seed = NULL,
                         verbose = 1,
                         keep_training_data = TRUE,
                         target_unlabeled = NULL,
                         mixup_lambda_on = c(0.7, 0.9),
                         mixup_lambda_off = c(0.5, 0.9),
                         mixup_lambdas = NULL,
                         mixup_warmup = 0.3,
                         mixup_ema_decay = 0.999,
                         mixup_ema_warmup_decay = 0.99,
                         ot_weight = 1,
                         precision_weight = 0.01,
                         alignment = TRUE,
                         mixup_target = "student",
                         mixup_heterogeneity_threshold = 0.80) {

  verbose       <- as.numeric(verbose)
  mixup_lambdas <- quasar_resolve_mixup_lambdas(mixup_lambdas)

  quasar_validate_architectures(architectures)

  uncertainty = TRUE

  if (!is.null(seed)) {
    set.seed(seed)
    torch_manual_seed(seed)
  }


  pseudobulk   <- as.matrix(pseudobulk)
  ground_truth <- as.matrix(ground_truth)

  if (nrow(ground_truth) != ncol(pseudobulk) && ncol(ground_truth) == ncol(pseudobulk)) {
    ground_truth <- t(ground_truth)
  }
  if (nrow(ground_truth) != ncol(pseudobulk)) {
    stop("ground_truth and pseudobulk sample counts differ")
  }
  if (is.null(colnames(ground_truth))) {
    colnames(ground_truth) <- paste0("celltype_", seq_len(ncol(ground_truth)))
  }
  if (is.null(rownames(pseudobulk))) {
    rownames(pseudobulk) <- paste0("gene_", seq_len(nrow(pseudobulk)))
  }

  celltypes <- colnames(ground_truth)
  genes     <- rownames(pseudobulk)


  n_members <- if (isTRUE(uncertainty)) as.integer(n_ensemble) else 1L
  do_bde    <- isTRUE(uncertainty) && retrain_fraction > 0 && n_members > 1L

  members   <- list()
  retrained <- list()
  arch_no   <- 0L


  for (arch in names(architectures)) {

    arch_no <- arch_no + 1L
    layout  <- quasar_split_architecture(architectures[[arch]])

    for (m in seq_len(n_members)) {

      if (!is.null(seed)) {
        member_seed <- as.integer(seed + arch_no * 1000L + m)
        set.seed(member_seed)
        torch_manual_seed(member_seed)
      }

      member <- quasar_fit_member(
        pseudobulk            = pseudobulk,
        proportions           = ground_truth,
        n_steps               = n_steps,
        n_epochs              = n_epochs,
        encoder_dims          = layout$encoder_dims,
        encoder_dropouts      = layout$encoder_dropouts,
        predictor_dims        = layout$predictor_dims,
        predictor_dropouts    = layout$predictor_dropouts,
        lr                    = lr,
        batch_size            = batch_size,
        shuffle_buffer        = shuffle_buffer,
        device                = device,
        verbose               = verbose,
        status_label          = sprintf("member %d/%d", m, n_members),
        retrain_fraction      = retrain_fraction,
        save_checkpoint       = do_bde,
        log_every             = log_every,
        target_unlabeled      = target_unlabeled,
        mixup_lambda_on       = mixup_lambda_on,
        mixup_lambda_off      = mixup_lambda_off,
        mixup_lambdas         = mixup_lambdas,
        mixup_warmup          = mixup_warmup,
        mixup_ema_decay       = mixup_ema_decay,
        mixup_ema_warmup_decay = mixup_ema_warmup_decay,
        ot_weight             = ot_weight,
        precision_weight      = precision_weight,
        alignment             = alignment,
        mixup_target          = mixup_target,
        mixup_heterogeneity_threshold = mixup_heterogeneity_threshold
      )

      key <- paste0(arch, "_m", m)
      members[[key]] <- member

      if (do_bde) {
        retrained[[key]] <- quasar_refit_member(member, pseudobulk, verbose)
      }
    }
  }


  train_args <- list(
    n_steps              = n_steps,
    n_epochs             = n_epochs,
    n_ensemble           = n_ensemble,
    architectures        = architectures,
    batch_size           = batch_size,
    shuffle_buffer       = shuffle_buffer,
    lr                   = lr,
    log_every            = log_every,
    use_mixup            = !is.null(target_unlabeled),
    mixup_lambda_on      = mixup_lambda_on,
    mixup_lambda_off     = mixup_lambda_off,
    mixup_lambdas        = mixup_lambdas,
    mixup_warmup         = mixup_warmup,
    mixup_ema_decay      = mixup_ema_decay,
    mixup_ema_warmup_decay = mixup_ema_warmup_decay,
    ot_weight            = ot_weight,
    precision_weight     = precision_weight,
    alignment            = alignment,
    mixup_target         = mixup_target,
    mixup_heterogeneity_threshold = mixup_heterogeneity_threshold
  )

  quasar_model(
    members           = members,
    members_retrained = retrained,
    celltypes         = celltypes,
    genes             = genes,
    uncertainty       = uncertainty,
    retrain_fraction  = retrain_fraction,
    ci                = ci,
    n_sim             = n_sim,
    schedule          = members[[1]]$schedule,
    train_args        = train_args,
    device            = members[[1]]$device,
    background        = if (isTRUE(keep_training_data)) pseudobulk else NULL
  )
}


#' Collect member predictions
#'
#' Runs each ensemble member on the target matrix without gradients.
#'
#' @return Lists pred, dirvar, and a0 containing member means, variances, and
#'   extended flexible Dirichlet parameters.
#' @keywords internal
#' @md
#' @noRd
quasar_collect_members <- function(members, bulk_matrix, celltypes) {

  samples <- colnames(bulk_matrix)
  if (is.null(samples)) {
    samples <- paste0("sample_", seq_len(ncol(bulk_matrix)))
  }

  pred   <- vector("list", length(members))
  dirvar <- vector("list", length(members))
  a0     <- vector("list", length(members))

  for (i in seq_along(members)) {

    net <- members[[i]]$net
    dev <- net$parameters[[1]]$device
    xb  <- torch_tensor(t(as.matrix(bulk_matrix)), dtype = torch_float32())$to(device = dev)

    net$eval()
    out <- with_no_grad(net(xb))

    prop_m <- as.matrix(out$C$detach()$cpu())
    var_m  <- as.matrix(out$var$detach()$cpu())
    a0_v   <- as.matrix(out$efd$detach()$cpu())

    dimnames(prop_m) <- list(samples, celltypes)
    dimnames(var_m)  <- list(samples, celltypes)
    rownames(a0_v)   <- samples

    pred[[i]]   <- prop_m
    dirvar[[i]] <- var_m
    a0[[i]]     <- a0_v
  }

  names(pred)   <- names(members)
  names(dirvar) <- names(members)
  names(a0)     <- names(members)

  list(pred = pred, dirvar = dirvar, a0 = a0)
}


#' Average member predictions
#'
#' Combines member means and optionally summarizes their variances.
#'
#' @return A list of ensemble proportions and available variance components.
#' @keywords internal
#' @md
#' @noRd
quasar_aggregate_mean <- function(pred_list, dirvar_list = NULL) {

  n_members <- length(pred_list)
  dn        <- dimnames(pred_list[[1]])
  arr       <- simplify2array(pred_list)

  cell_proportions <- if (n_members > 1) apply(arr, c(1, 2), mean) else arr[, , 1]
  dimnames(cell_proportions) <- dn

  out <- list(cell_proportions = cell_proportions)

  if (!is.null(dirvar_list)) {
    varr <- simplify2array(dirvar_list)
    dv   <- if (n_members > 1) apply(varr, c(1, 2), mean) else varr[, , 1]
    dimnames(dv) <- dn
    out$dirichlet_variance <- dv
  }

  out
}


#' Draw predictive ensemble compositions
#'
#' Combines bootstrap-refit and between-member uncertainty with optional
#' aleatoric sampling, normalizing each composition to the simplex.
#'
#' @return An array with dimensions draws by samples by cell types.
#' @keywords internal
#' @md
#' @noRd
quasar_sample_compositions <- function(pred_list,
                                       pred_retrain_list = NULL,
                                       a0_list = NULL,
                                       dirvar_list = NULL,
                                       n_sim = 2000,
                                       aleatoric = TRUE,
                                       eps = 1e-9,
                                       max_reject = 20,
                                       on_progress = NULL) {

  n_members <- length(pred_list)
  mu_bar    <- Reduce(`+`, pred_list) / n_members
  n_samples <- nrow(mu_bar)
  n_types   <- ncol(mu_bar)

  spread <- lapply(pred_list, function(p) p - mu_bar)

  classical <- if (!is.null(pred_retrain_list)) {
    lapply(seq_len(n_members), function(i) pred_list[[i]] - pred_retrain_list[[i]])
  } else {
    lapply(seq_len(n_members), function(i) matrix(0, n_samples, n_types))
  }

  if (is.null(a0_list) && !is.null(dirvar_list)) {
    a0_list <- lapply(seq_len(n_members), function(i) {
      m <- pred_list[[i]]
      v <- dirvar_list[[i]]
      pmax(rowMeans(m * (1 - m) / pmax(v, .Machine$double.eps) - 1), n_types)
    })
  }

  draws <- array(NA_real_, dim = c(n_sim, n_samples, n_types))

  for (s in seq_len(n_sim)) {

    ok    <- FALSE
    tries <- 0

    while (!ok && tries <= max_reject) {
      tries <- tries + 1

      w   <- rnorm(n_members, sd = 1 / sqrt(max(n_members - 1, 1)))
      v   <- rnorm(n_members, sd = 1 / sqrt(n_members))
      tsc <- if (n_members > 1) 1 / sqrt(rchisq(1, df = n_members - 1) / (n_members - 1)) else 1

      perturbation <- matrix(0, n_samples, n_types)
      for (i in seq_len(n_members)) {
        perturbation <- perturbation + (w[i] / sqrt(n_members)) * spread[[i]] + v[i] * classical[[i]]
      }

      mu_s <- mu_bar + tsc * perturbation
      ok   <- all(mu_s > 0)
    }

    if (!ok) {
      mu_s <- pmax(mu_s, eps)
      mu_s <- mu_s / rowSums(mu_s)
    }

    if (isTRUE(aleatoric) && !is.null(a0_list)) {
      m   <- sample.int(n_members, 1)
      par <- a0_list[[m]]
      if (is.matrix(par) && ncol(par) == 3L * n_types) {
        # flexible-Dirichlet draw of member m, moved onto mu_s by a simplex perturbation
        g <- quasar_efd_sample(par) * mu_s / pmax(pred_list[[m]], eps)
      } else {
        shape <- pmax(mu_s * as.numeric(par), eps)
        g     <- pmax(matrix(rgamma(n_samples * n_types, shape = as.vector(shape), rate = 1),
                             n_samples, n_types), eps)
      }
      draws[s, , ] <- g / rowSums(g)
    } else {
      draws[s, , ] <- mu_s
    }

    # Reports progress only; it draws no random numbers, so the draws are the
    # same with or without it.
    if (!is.null(on_progress)) on_progress(s)
  }

  dimnames(draws) <- list(NULL, rownames(mu_bar), colnames(mu_bar))

  draws
}


#' Extract marginal predictive quantiles
#'
#' Computes a quantile over draws for every sample and cell type.
#'
#' @return A samples-by-cell-types matrix.
#' @keywords internal
#' @md
#' @noRd
quasar_draw_quantiles <- function(draws, p) {

  apply(draws, c(2, 3), quantile, probs = p, names = FALSE)
}


# Relative zero floor for the lower prediction bound: a bound below `rel` times the predicted proportion is set to 0.
# The Monte Carlo draws (Dirichlet/EFD) are strictly positive, so for an absent cell type the lower quantile lands just
# above 0 (e.g. 1e-10) instead of at 0. A bound that is a real fraction of the prediction is kept, however small it is in
# absolute terms, so rare cell types keep lower bounds below 0.1%.
#' Set negligible lower bounds to zero
#'
#' Replaces lower bounds smaller than a relative fraction of the predicted
#' mean with zero.
#'
#' @return The adjusted lower-bound matrix.
#' @keywords internal
#' @md
#' @noRd
quasar_relative_zero_floor <- function(lower, mean, rel = 0.01) {

  lower[lower < rel * mean] <- 0
  lower
}


#' Combine ensemble uncertainty components
#'
#' Computes variance components, confidence bounds, and prediction bounds
#' from member predictions and optional bootstrap refits.
#'
#' @return A list of samples-by-cell-types prediction matrices and optional draws.
#' @keywords internal
#' @md
#' @noRd
quasar_aggregate_uncertainty <- function(pred_list,
                                         dirvar_list,
                                         ci = 0.95,
                                         pred_retrain_list = NULL,
                                         a0_list = NULL,
                                         n_sim = 2000,
                                         keep_draws = FALSE) {

  n_members <- length(pred_list)
  dn        <- dimnames(pred_list[[1]])
  parr      <- simplify2array(pred_list)
  varr      <- simplify2array(dirvar_list)

  if (n_members > 1) {
    cell_proportions <- apply(parr, c(1, 2), mean)
    model_variance   <- apply(parr, c(1, 2), var)
  } else {
    cell_proportions <- parr[, , 1]
    model_variance   <- matrix(0, nrow(cell_proportions), ncol(cell_proportions))
  }

  dirichlet_variance <- if (n_members > 1) apply(varr, c(1, 2), mean) else varr[, , 1]

  classical_variance <- if (!is.null(pred_retrain_list) && length(pred_retrain_list)) {
    Reduce(`+`, lapply(seq_len(n_members), function(i) (pred_list[[i]] - pred_retrain_list[[i]])^2)) / n_members
  } else {
    matrix(0, nrow(cell_proportions), ncol(cell_proportions))
  }

  epistemic_variance <- classical_variance + model_variance / max(n_members, 1)

  lo_p <- (1 - ci) / 2
  hi_p <- 1 - lo_p

  if (n_members > 1) {
    # Confidence interval (Bootstrapped Deep Ensembles, Algorithm 1 / Theorem 3.3):
    # analytic t-interval on sigma^2_classical + sigma^2_optim / M with M - 1 df,
    # clipped to the [0, 1] range of a proportion.
    t_crit <- qt(hi_p, df = n_members - 1)
    ci_sd  <- sqrt(pmax(epistemic_variance, 0))

    ci_lower <- pmax(cell_proportions - t_crit * ci_sd, 0)
    ci_upper <- pmin(cell_proportions + t_crit * ci_sd, 1)

    # Prediction interval: Monte Carlo draws including the aleatoric term.
    pi_draws <- quasar_sample_compositions(pred_list, pred_retrain_list, a0_list, dirvar_list,
                                           n_sim = n_sim, aleatoric = TRUE)

    pi_lower <- quasar_relative_zero_floor(quasar_draw_quantiles(pi_draws, lo_p), cell_proportions)
    pi_upper <- quasar_draw_quantiles(pi_draws, hi_p)
  } else {
    z     <- qnorm(hi_p)
    pi_sd <- sqrt(dirichlet_variance)

    ci_lower <- cell_proportions
    ci_upper <- cell_proportions
    pi_lower <- quasar_relative_zero_floor(pmax(cell_proportions - z * pi_sd, 0), cell_proportions)
    pi_upper <- pmin(cell_proportions + z * pi_sd, 1)
    pi_draws <- NULL
  }

  out <- list(
    cell_proportions   = cell_proportions,
    model_variance     = model_variance,
    classical_variance = classical_variance,
    epistemic_variance = epistemic_variance,
    dirichlet_variance = dirichlet_variance,
    ci_lower           = ci_lower,
    ci_upper           = ci_upper,
    pi_lower           = pi_lower,
    pi_upper           = pi_upper
  )

  out <- lapply(out, function(m) {
    dimnames(m) <- dn
    m
  })

  if (isTRUE(keep_draws)) {
    out$pi_draws <- pi_draws
  }

  out
}


#' Predict cell-type proportions and uncertainty
#'
#' Applies a trained QUASAR ensemble to expression data and combines member
#' predictions into proportions, variance components, and intervals.
#'
#' @param model A model returned by \code{\link[=quasar_train]{quasar_train()}} or a fit returned by \code{\link[=quasar]{quasar()}}.
#' @param bulk_matrix Numeric genes-by-samples matrix on the training expression
#'   scale. All model genes must be present; named rows are reordered to match
#'   the model and extra genes are discarded. Without row names, rows must
#'   already be in training order and the gene count must match.
#' @param ci Nominal interval coverage; NULL uses the model setting.
#' @param n_sim Number of Monte Carlo predictive draws; NULL uses the model setting.
#' @param return_variance Logical, retained for the mean-only aggregation branch.
#'   The current implementation always computes uncertainty, so this argument
#'   does not suppress the returned variance components.
#' @param keep_draws Include the Monte Carlo array pi_draws for an ensemble.
#'   For a single member this field is NULL.
#' @param verbose Numeric verbosity; values at least one print a prediction summary.
#'
#' @details
#' Prediction does not repeat gene filtering or CPM normalization. Prepare inputs
#' consistently with training. Network-level log1p and range scaling still apply.
#' For multiple members, confidence intervals use a Student t critical value with
#' M - 1 degrees of freedom and epistemic variance equal to classical_variance
#' plus model_variance / M. Prediction intervals use composition draws including
#' aleatoric uncertainty. With one member, confidence bounds equal the mean and
#' prediction bounds use a normal approximation to the aleatoric variance.
#' Lower prediction bounds below one percent of the predicted mean are set to zero.
#' Set the R seed before prediction to reproduce Monte Carlo intervals.
#'
#' @return A list with samples-by-cell-types matrices cell_proportions,
#'   model_variance (between members), classical_variance (bootstrap refits),
#'   epistemic_variance, dirichlet_variance (aleatoric), ci_lower, ci_upper,
#'   pi_lower, and pi_upper. Also includes pred_per_member, dirvar_per_member,
#'   a0_per_member (extended flexible Dirichlet parameters),
#'   pred_retrain_per_member, celltypes, ci, and uncertainty. When requested,
#'   pi_draws has dimensions draws by samples by cell types.
#' @seealso \code{\link[=quasar_train]{quasar_train()}}, \code{\link[=quasar_picp_curve]{quasar_picp_curve()}}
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
#' # Reuse the fitted model with the normalized test expression.
#' set.seed(1)
#' pred <- quasar_predict(fit, fit$bulks$target_norm, keep_draws = TRUE)
#' head(pred$cell_proportions)
#' }
#' @md
#' @export
quasar_predict <- function(model,
                           bulk_matrix,
                           ci = NULL,
                           n_sim = NULL,
                           return_variance = TRUE,
                           keep_draws = FALSE,
                           verbose = 0) {

  model <- quasar_as_model(model)

  if (!length(model$members)) {
    stop("model contains no trained members")
  }

  uncertainty = TRUE

  uncertainty <- if (is.null(uncertainty)) model$uncertainty else uncertainty
  ci          <- if (is.null(ci)) model$ci else ci
  n_sim       <- if (is.null(n_sim)) model$n_sim else n_sim

  bulk_matrix <- quasar_align_genes(model, bulk_matrix)

  mem    <- quasar_collect_members(model$members, bulk_matrix, model$celltypes)
  mem_rt <- if (length(model$members_retrained)) {
    quasar_collect_members(model$members_retrained, bulk_matrix, model$celltypes)
  } else {
    NULL
  }

  agg <- if (isTRUE(uncertainty)) {
    quasar_aggregate_uncertainty(mem$pred, mem$dirvar, ci,
                                 if (!is.null(mem_rt)) mem_rt$pred else NULL,
                                 mem$a0, n_sim, keep_draws)
  } else {
    quasar_aggregate_mean(mem$pred, if (isTRUE(return_variance)) mem$dirvar else NULL)
  }

  quasar_say(verbose, "Predicted %d sample(s) across %d cell type(s).",
             ncol(bulk_matrix), length(model$celltypes))

  c(agg, list(
    pred_per_member         = mem$pred,
    dirvar_per_member       = mem$dirvar,
    a0_per_member           = mem$a0,
    pred_retrain_per_member = if (!is.null(mem_rt)) mem_rt$pred else NULL,
    celltypes               = model$celltypes,
    ci                      = ci,
    uncertainty             = isTRUE(uncertainty)
  ))
}


#' Summarize QUASAR variance components
#'
#' Prints mean variance components across all samples and cell types.
#'
#' @param pred A prediction from \code{\link[=quasar_predict]{quasar_predict()}} or a fit from \code{\link[=quasar]{quasar()}}.
#' @return Invisibly, a list with mean model, classical, epistemic, and aleatoric
#'   variance components.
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
#' quasar_uncertainty_report(fit)
#' }
#' @md
#' @export
quasar_uncertainty_report <- function(pred) {

  need <- c("model_variance", "classical_variance", "dirichlet_variance", "epistemic_variance")
  miss <- setdiff(need, names(pred))

  if (length(miss)) {
    stop("prediction is missing ", paste(miss, collapse = ", "))
  }

  mv <- mean(pred$model_variance)
  cv <- mean(pred$classical_variance)
  dv <- mean(pred$dirichlet_variance)
  ev <- mean(pred$epistemic_variance)

  cat("Variance decomposition (mean over samples x cell types)\n")
  cat(sprintf("  model      (across ensemble)          : %.3e\n", mv))
  cat(sprintf("  classical  (bootstrap refits)         : %.3e\n", cv))
  cat(sprintf("  epistemic  (classical + model / M)    : %.3e\n", ev))
  cat(sprintf("  aleatoric  (Dirichlet)                : %.3e\n", dv))
  cat(sprintf("  classical / model                     : %.3f\n", if (mv > 0) cv / mv else NA_real_))

  invisible(list(model = mv, classical = cv, epistemic = ev, aleatoric = dv))
}


#' Summarize ensemble MixUp histories
#'
#' Extracts per-member counts and average mixing coefficients and consistency
#' losses from the stored training histories.
#'
#' @param model A model from \code{\link[=quasar_train]{quasar_train()}} or a fit from \code{\link[=quasar]{quasar()}}.
#' @return A data frame with member, mixup_steps, mean_coef, and consistency_loss.
#'   mixup_steps counts finite recorded mixing coefficients.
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
#' quasar_mixup_report(fit)
#' }
#' @md
#' @export
quasar_mixup_report <- function(model) {

  model <- quasar_as_model(model)

  rows <- lapply(names(model$members), function(nm) {

    h  <- model$members[[nm]]$loss_histories
    on <- is.finite(h$mix_coef)

    data.frame(
      member           = nm,
      mixup_steps      = sum(on),
      mean_coef        = if (any(on)) mean(h$mix_coef[on]) else NA_real_,
      consistency_loss = if (any(is.finite(h$mixup_consistency))) mean(h$mixup_consistency, na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}
