
#' Choose the default torch device
#'
#' Selects CUDA when available and CPU otherwise.
#'
#' @return A torch device.
#' @keywords internal
#' @md
#' @noRd
#' @importFrom torch torch_isinf torch_isnan torch_sqrt torch_where torch_zeros_like
#' @importFrom torch torch_eye torch_lgamma torch_logsumexp nnf_log_softmax torch_minimum
#' @importFrom torch torch_get_rng_state torch_set_rng_state torch_zeros
quasar_get_device <- function() {

  if (cuda_is_available()) {
    return(torch_device("cuda"))
  }

  torch_device("cpu")
}


#' Resolve a torch device specification
#'
#' Converts a device string or chooses the default device for NULL.
#'
#' @return A torch device.
#' @keywords internal
#' @md
#' @noRd
quasar_resolve_device <- function(device) {

  if (is.null(device)) {
    return(quasar_get_device())
  }

  if (is.character(device)) {
    return(torch_device(device))
  }

  device
}


#' Normalize expression within each sample
#'
#' Clamps negative tensor entries to zero, applies log1p, and scales each
#' sample by its range with an epsilon denominator.
#'
#' @return A samples-by-genes tensor.
#' @keywords internal
#' @md
#' @noRd
quasar_norm_per_batch <- function(x, epsilon = 1e-8) {

  x <- torch_clamp(x, min = 0)
  x1 <- torch_log1p(x)

  lo <- x1$min(dim = 2, keepdim = TRUE)[[1]]
  hi <- x1$max(dim = 2, keepdim = TRUE)[[1]]

  (x1 - lo) / (hi - lo + epsilon)
}


#' Stabilize composition tensors
#'
#' Clamps composition entries away from zero and renormalizes rows.
#'
#' @return A tensor with positive entries and unit row sums.
#' @keywords internal
#' @md
#' @noRd
quasar_simplex_safe <- function(y, eps = 1e-6) {

  y <- torch_clamp(y, min = eps)

  y / y$sum(dim = 2, keepdim = TRUE)
}


#' Calculate tensor correlations by cell type
#'
#' Computes Pearson-style correlations across samples and replaces non-finite
#' results with zero.
#'
#' @return A tensor of correlations, one per cell type.
#' @keywords internal
#' @md
#' @noRd
quasar_correlation <- function(pred, truth) {

  eps <- torch_tensor(1e-8, dtype = pred$dtype, device = pred$device)

  p <- pred$transpose(1, 2)
  t <- truth$transpose(1, 2)
  p <- p - p$mean(dim = 2, keepdim = TRUE)
  t <- t - t$mean(dim = 2, keepdim = TRUE)

  num <- torch_sum(p * t, dim = 2)
  den <- torch_sqrt(torch_sum(p$pow(2), dim = 2) * torch_sum(t$pow(2), dim = 2) + eps)
  r   <- num / den

  torch_where(torch_isnan(r) | torch_isinf(r), torch_zeros_like(r), r)
}


# Extended flexible Dirichlet (Ongaro & Migliorati; Ascari et al. 2024): sum_j w_j Dir(a + tau_j e_j).
# Scenario j puts extra mass tau_j on cell type j, so confusable types get wide, anti-correlated spread.
#' Calculate extended flexible Dirichlet moments
#'
#' Combines component means and variances using the scenario weights.
#'
#' @return A list with mean tensor mu and nonnegative variance tensor var.
#' @keywords internal
#' @md
#' @noRd
quasar_efd_moments <- function(a, tau, w) {

  k     <- a$size(2)
  b_sum <- a$sum(dim = 2, keepdim = TRUE) + tau
  eye   <- torch_eye(k, device = a$device)$unsqueeze(1)
  lam   <- (a$unsqueeze(2) + tau$unsqueeze(3) * eye) / b_sum$unsqueeze(3)
  mu    <- (w$unsqueeze(3) * lam)$sum(dim = 2)
  var   <- (w$unsqueeze(3) * (lam * (1 - lam) / (b_sum$unsqueeze(3) + 1) + lam$pow(2)))$sum(dim = 2) - mu$pow(2)

  list(mu = mu, var = var$clamp(min = 0))
}


#' Evaluate extended flexible Dirichlet loss
#'
#' Evaluates the scenario mixture with log-sum-exp after stabilizing target
#' compositions.
#'
#' @return A scalar tensor containing mean negative log likelihood.
#' @keywords internal
#' @md
#' @noRd
quasar_efd_nll <- function(a, tau, log_w, y, eps = 1e-6) {

  y     <- quasar_simplex_safe(y, eps)
  ly    <- torch_log(y)
  a_sum <- a$sum(dim = 2, keepdim = TRUE)
  base  <- ((a - 1) * ly)$sum(dim = 2, keepdim = TRUE) - torch_lgamma(a)$sum(dim = 2, keepdim = TRUE)
  comp  <- torch_lgamma(a_sum + tau) - torch_lgamma(a + tau) + torch_lgamma(a) + tau * ly

  -torch_logsumexp(log_w + base + comp, dim = 2)$mean()
}


#' Build dense neural-network blocks
#'
#' Creates linear and leaky-ReLU layers with optional dropout.
#'
#' @return An ordered list of torch layers.
#' @keywords internal
#' @md
#' @noRd
quasar_dense_blocks <- function(in_dim, dims, dropouts) {

  layers <- list()
  prev   <- as.integer(in_dim)

  for (i in seq_along(dims)) {
    layers <- c(layers, list(nn_linear(prev, as.integer(dims[[i]])),
                             nn_leaky_relu(negative_slope = 0.2)))
    if (dropouts[[i]] > 0) {
      layers <- c(layers, list(nn_dropout(p = dropouts[[i]])))
    }
    prev <- as.integer(dims[[i]])
  }

  layers
}


#' Construct the QUASAR neural network
#'
#' Defines an encoder and predictor with a proportion mean and an extended
#' flexible Dirichlet uncertainty head. The forward method normalizes expression
#' before applying the network.
#'
#' @return A torch module generator used by quasar_fit_member.
#' @keywords internal
#' @md
#' @noRd
quasar_net <- nn_module(
  classname = "quasar_net",

  initialize = function(input_dim,
                        output_dim,
                        encoder_dims = c(512, 256),
                        encoder_dropouts = c(0, 0),
                        predictor_dims = c(128, 64),
                        predictor_dropouts = c(0, 0)) {

    stopifnot(length(encoder_dims) == length(encoder_dropouts), length(encoder_dims) >= 1,
              length(predictor_dims) == length(predictor_dropouts), length(predictor_dims) >= 1)

    self$inputdim  <- as.integer(input_dim)
    self$outputdim <- as.integer(output_dim)

    layers <- quasar_dense_blocks(as.integer(input_dim), encoder_dims, encoder_dropouts)

    self$encdim         <- as.integer(encoder_dims[[length(encoder_dims)]])
    self$encoder_length <- length(layers)

    layers <- c(layers,
                quasar_dense_blocks(self$encdim, predictor_dims, predictor_dropouts),
                list(nn_linear(as.integer(predictor_dims[[length(predictor_dims)]]), 3L * self$outputdim + 1L)))

    self$net <- do.call(nn_sequential, layers)
  },

  prenorm = function(x) {
    quasar_norm_per_batch(x)
  },

  head_from_logits = function(o, detach_efd_mean = FALSE) {

    # Outputs: mean logits (k), precision A (1), scenario weights w (k), shift shares rho (k).
    # a is solved so that the mixture mean equals mu exactly: alpha_sum = A, scenario shift s = w tau / (A + tau).
    k     <- self$outputdim
    mu    <- nnf_softmax(o$narrow(2, 1, k), dim = 2)
    # Optionally stop gradients through the mean in the EFD parameter construction.
    mu_efd <- if (detach_efd_mean) mu$detach() else mu
    # Shared precision on a log scale: A = exp(o), so large precisions (low-noise data) are reachable within
    # training; the logit is capped at 12 (A <= ~1.6e5) for numerical safety.
    A     <- torch_exp(o$narrow(2, k + 1L, 1)$clamp(max = 12)) + 1e-4
    log_w <- nnf_log_softmax(o$narrow(2, k + 2L, k), dim = 2)
    w     <- log_w$exp()
    rho   <- 0.99 * torch_sigmoid(o$narrow(2, 2L * k + 2L, k))
    s     <- rho * torch_minimum(w, mu_efd)
    tau   <- s * A / (w - s)$clamp(min = 1e-12)
    a     <- ((mu_efd - s) / (w / (A + tau))$sum(dim = 2, keepdim = TRUE))$clamp(min = 1e-6)
    mom   <- quasar_efd_moments(a, tau, w)
    a0    <- A + (w * tau)$sum(dim = 2, keepdim = TRUE)

    # A is the shared precision (alpha_sum); a0 = A + sum(w tau) adds the scenario part that carries the per-type spread.
    list(C = mu, mu = mu, a = a, tau = tau, w = w, log_w = log_w, efd = torch_cat(list(a, tau, w), dim = 2),
         alpha = mu * a0, Phi = a0, a0 = a0, A = A, var = mom$var, logits = o)
  },

  forward_normalized = function(x) {
    self$head_from_logits(self$net(x))
  },

  encode_normalized = function(x) {
    h <- x
    for (i in seq_len(self$encoder_length)) {
      h <- self$net[[i]](h)
    }
    h
  },

  head_from_embedding = function(h, detach_efd_mean = FALSE) {
    o <- h
    for (i in seq.int(self$encoder_length + 1L, length(self$net))) {
      o <- self$net[[i]](o)
    }
    self$head_from_logits(o, detach_efd_mean = detach_efd_mean)
  },

  forward = function(x) {
    self$forward_normalized(self$prenorm(x))
  }
)


#' Create a buffered training sampler
#'
#' Maintains a circular source stream and randomly selects entries from its
#' replacement buffer.
#'
#' @return A function accepting a batch size and returning row indices.
#' @keywords internal
#' @md
#' @noRd
quasar_stream_sampler <- function(n_rows, buffer_size = 1000L) {

  if (n_rows < 1L) {
    stop("Cannot sample an empty dataset")
  }

  buf_size    <- min(as.integer(buffer_size), as.integer(n_rows))
  buffer      <- seq_len(buf_size)
  next_source <- if (buf_size < n_rows) buf_size + 1L else 1L

  function(bs) {
    out <- integer(bs)
    for (i in seq_len(bs)) {
      pick           <- sample.int(length(buffer), 1L)
      out[[i]]       <- buffer[[pick]]
      buffer[[pick]] <<- next_source
      next_source    <<- if (next_source + 1L > n_rows) 1L else next_source + 1L
    }
    out
  }
}


#' Create an epoch training sampler
#'
#' Traverses shuffled row permutations and begins a fresh permutation when
#' the current one is exhausted.
#'
#' @return A function accepting a batch size and returning row indices.
#' @keywords internal
#' @md
#' @noRd
quasar_epoch_sampler <- function(n_rows) {

  if (n_rows < 1L) {
    stop("Cannot sample an empty dataset")
  }

  perm <- sample.int(n_rows)
  pos  <- 1L

  function(bs) {
    out <- integer(0)
    while (length(out) < bs) {
      take <- min(bs - length(out), n_rows - pos + 1L)
      out  <- c(out, perm[pos:(pos + take - 1L)])
      pos  <<- pos + take
      if (pos > n_rows) {
        perm <<- sample.int(n_rows)
        pos  <<- 1L
      }
    }
    out
  }
}


#' Resolve an iteration or epoch training schedule
#'
#' Converts an optional epoch count into iterations for the given data and
#' batch size.
#'
#' @return A list with n_steps, mode, steps_per_epoch, and n_epochs.
#' @keywords internal
#' @md
#' @noRd
quasar_resolve_schedule <- function(n_steps, n_epochs, n_rows, batch_size) {

  if (!is.null(n_epochs)) {
    n_epochs <- as.integer(n_epochs)
    if (n_epochs < 1L) {
      stop("n_epochs must be at least 1")
    }
    steps_per_epoch <- max(1L, as.integer(ceiling(n_rows / batch_size)))
    return(list(n_steps = steps_per_epoch * n_epochs, mode = "epoch",
                steps_per_epoch = steps_per_epoch, n_epochs = n_epochs))
  }

  list(n_steps = as.integer(n_steps), mode = "iteration",
       steps_per_epoch = NA_integer_, n_epochs = NA_integer_)
}


#' Align unlabeled target expression for training
#'
#' Checks target dimensions and finite values and orders named genes to
#' match the training features.
#'
#' @return A samples-by-genes numeric matrix.
#' @keywords internal
#' @md
#' @noRd
quasar_align_target <- function(target_unlabeled, genes, n_genes) {

  x <- as.matrix(target_unlabeled)

  if (!is.null(genes) && !is.null(rownames(x))) {
    absent <- setdiff(genes, rownames(x))
    if (length(absent)) {
      stop(sprintf("target_unlabeled is missing %d training gene(s), e.g. %s",
                   length(absent), paste(head(absent, 5), collapse = ", ")))
    }
    x <- x[genes, , drop = FALSE]
  } else if (nrow(x) != n_genes) {
    stop("target_unlabeled must be genes x samples over the training genes")
  }

  if (ncol(x) < 1L) {
    stop("target_unlabeled contains no samples")
  }
  if (any(!is.finite(x))) {
    stop("target_unlabeled must be finite")
  }

  t(x)
}


#' Validate network and training settings
#'
#' Checks layer widths, dropout rates, iteration count, batch size, sampling
#' buffer, and resume offset.
#'
#' @return TRUE invisibly, or an error for invalid settings.
#' @keywords internal
#' @md
#' @noRd
quasar_validate_training <- function(encoder_dims,
                                     encoder_dropouts,
                                     predictor_dims,
                                     predictor_dropouts,
                                     n_steps,
                                     batch_size,
                                     shuffle_buffer,
                                     step_offset) {

  if (length(encoder_dims) != length(encoder_dropouts) || length(encoder_dims) < 1L ||
      any(!is.finite(encoder_dims)) || any(encoder_dims < 1)) {
    stop("encoder_dims and encoder_dropouts must have the same positive length")
  }
  if (length(predictor_dims) != length(predictor_dropouts) || length(predictor_dims) < 1L ||
      any(!is.finite(predictor_dims)) || any(predictor_dims < 1)) {
    stop("predictor_dims and predictor_dropouts must have the same positive length")
  }

  drops <- c(encoder_dropouts, predictor_dropouts)
  if (any(!is.finite(drops)) || any(drops < 0) || any(drops >= 1)) {
    stop("dropouts must satisfy 0 <= dropout < 1")
  }
  if (length(n_steps) != 1L || !is.finite(n_steps) || n_steps < 1) {
    stop("n_steps must be at least 1")
  }
  if (batch_size < 2L) {
    stop("batch_size must be at least 2")
  }
  if (shuffle_buffer < 1L) {
    stop("shuffle_buffer must be positive")
  }
  if (step_offset < 0L || step_offset >= n_steps) {
    stop("step_offset must satisfy 0 <= step_offset < n_steps")
  }

  invisible(TRUE)
}


#' Check for a finite scalar
#'
#' Tests that an input has length one and is finite.
#'
#' @return A logical scalar.
#' @keywords internal
#' @md
#' @noRd
quasar_is_scalar <- function(v) {

  length(v) == 1L && is.finite(v)
}


#' Validate adaptation and refit settings
#'
#' Checks MixUp ranges and weights, warm-up and refit fractions, and alignment
#' weight.
#'
#' @return TRUE invisibly, or an error for invalid settings.
#' @keywords internal
#' @md
#' @noRd
quasar_validate_method <- function(mixup_lambda_on, mixup_lambda_off, mixup_lambdas, mixup_warmup, retrain_fraction,
                                   ot_weight) {

  for (nm in c("mixup_lambda_on", "mixup_lambda_off")) {
    r <- get(nm)
    if (length(r) != 2L || any(!is.finite(r)) || r[[1]] < 0 || r[[2]] > 1 || r[[1]] > r[[2]]) {
      stop(sprintf("%s must be c(lo, hi) with 0 <= lo <= hi <= 1", nm))
    }
  }
  if (!quasar_is_scalar(ot_weight) || ot_weight < 0) {
    stop("ot_weight must be a nonnegative number")
  }
  if (length(mixup_lambdas) != 3L || any(!is.finite(mixup_lambdas)) || any(mixup_lambdas < 0)) {
    stop("mixup_lambdas must be three nonnegative weights")
  }
  if (mixup_lambdas[[1]] != 0) {
    stop("mixup_lambdas[1] must be 0")
  }
  if (!quasar_is_scalar(retrain_fraction) || retrain_fraction < 0 || retrain_fraction >= 1) {
    stop("retrain_fraction must lie in [0, 1)")
  }
  if (!quasar_is_scalar(mixup_warmup) || mixup_warmup < 0 || mixup_warmup >= 1 - retrain_fraction) {
    stop(sprintf("mixup_warmup must satisfy 0 <= mixup_warmup < 1 - retrain_fraction (= %.3f)",
                 1 - retrain_fraction))
  }

  invisible(TRUE)
}


#' Locate the mixing schedule boundaries
#'
#' Converts warm-up and freeze fractions into iteration indices.
#'
#' @return A list with warmup_step and freeze_step.
#' @keywords internal
#' @md
#' @noRd
quasar_mixup_steps <- function(n_steps, warmup, freeze_fraction) {

  freeze_step <- if (freeze_fraction >= 1) {
    as.integer(n_steps)
  } else {
    as.integer(max(1L, floor(n_steps * freeze_fraction)))
  }

  list(warmup_step = as.integer(floor(n_steps * warmup)), freeze_step = freeze_step)
}


#' Select the current consistency weight
#'
#' Selects a weight from the warm-up, mixing, or final training phase.
#'
#' @return One numeric consistency weight.
#' @keywords internal
#' @md
#' @noRd
quasar_mixup_lambda <- function(global_step, steps, lambdas) {

  if (global_step <= steps$warmup_step) {
    return(lambdas[[1]])
  }

  if (global_step <= steps$freeze_step) {
    return(lambdas[[2]])
  }

  lambdas[[3]]
}


# Default MixUp weights (warm-up / MixUp phase / after the freeze step): 15 / 10 for the student-target consistency next to
# the KL mean loss (2026-11-16 real-bulk study, GSE65133).
#' Resolve default consistency weights
#'
#' Uses the supplied weights or c(0, 15, 10) when they are NULL.
#'
#' @return A vector of three consistency weights.
#' @keywords internal
#' @md
#' @noRd
quasar_resolve_mixup_lambdas <- function(mixup_lambdas) {

  if (!is.null(mixup_lambdas)) {
    return(mixup_lambdas)
  }

  c(0, 15, 10)
}


# Supervised loss, faithful heteroscedastic regression (Stirn et al., AISTATS 2023):
# - the mean (cell proportions) is trained by KL(y || mu) alone, through the whole network;
# - the EFD NLL and the precision penalty train only the uncertainty outputs (A, w, rho): they see the mean and the shared
#   representation (input of the last layer) detached, so they never move the mean or the shared layers.
# Forward values are those of the plain network; only the gradient routing differs.
#' Compute supervised mean and uncertainty losses
#'
#' Trains proportions with KL divergence while detaching the shared
#' representation and mean from the uncertainty loss gradient.
#'
#' @return A list with predictions p, kl, efd_nll, and precision_reg tensors.
#' @keywords internal
#' @md
#' @noRd
quasar_supervised_loss <- function(net, h_src, y, precision_weight = 0.01, eps = 1e-7) {

  k        <- net$outputdim
  n_layers <- length(net$net)

  z <- h_src
  for (i in seq.int(net$encoder_length + 1L, n_layers - 1L)) {
    z <- net$net[[i]](z)
  }
  o_mean <- net$net[[n_layers]](z)
  o_unc  <- net$net[[n_layers]](z$detach())
  o      <- torch_cat(list(o_mean$narrow(2, 1, k), o_unc$narrow(2, k + 1L, o_unc$size(2) - k)), dim = 2)
  p      <- net$head_from_logits(o, detach_efd_mean = TRUE)

  yk <- y$clamp(min = eps)
  kl <- (yk * (yk$log() - p$mu$clamp(min = eps)$log()))$sum(dim = 2)$mean()

  efd_nll <- quasar_efd_nll(p$a, p$tau, p$log_w, y)
  # Precision penalty on the shared precision A only, weighted by precision_weight (default 0.01). It keeps the overall
  # precision from growing without bound, while the EFD scenario part (sum(w tau) in a0) stays free, so harder cell types
  # can get wider intervals than easier ones. It trains only the uncertainty outputs, so it does not change the mean.
  precision_reg <- precision_weight * p$A$mean()

  list(p = p, kl = kl, efd_nll = efd_nll, precision_reg = precision_reg)
}


#' Compute teacher-based dual MixUp consistency
#'
#' Compares predictions for target-dominant and source-dominant embeddings
#' with mixtures of source truth and fixed teacher target proportions.
#'
#' @return A scalar mean-squared consistency loss tensor.
#' @keywords internal
#' @md
#' @noRd
quasar_dual_mixup_consistency <- function(net, h_td, h_sd, lam, y_source, teacher_target) {

  # Dual MixUp: a target-dominant mix (share lam of the real sample) and a source-dominant mix (share 1 - lam). Each mixed
  # composition combines the EMA teacher's predicted mean for the real sample with the source ground truth (no gradient);
  # the loss is the mean of the two MSEs on the predicted mean, so the MixUp shapes only the mean and the precision is
  # learned from the supervised loss alone.
  p_td <- net$head_from_embedding(h_td)$mu
  p_sd <- net$head_from_embedding(h_sd)$mu

  0.5 * (torch_mean((p_td - (lam * teacher_target + (1 - lam) * y_source))$pow(2)) +
         torch_mean((p_sd - ((1 - lam) * teacher_target + lam * y_source))$pow(2)))
}


# Dual MixUp consistency with the student's own prediction for the real sample (gradient flows through it). Target of the
# target-dominant mix: lam * f(real) + (1 - lam) * y_source; of the source-dominant mix: (1 - lam) * f(real) + lam * y_source.
# Unlike the EMA-teacher target, the real side of the target can move, so the consistency term can correct the level of the
# real readings (the pseudobulk side stays anchored on the true pseudobulk proportions).
#' Compute student-based dual MixUp consistency
#'
#' Uses the student target prediction in both mixed composition targets,
#' allowing gradients through the real-sample prediction.
#'
#' @return A scalar mean-squared consistency loss tensor.
#' @keywords internal
#' @md
#' @noRd
quasar_dual_mixup_student <- function(net, h_td, h_sd, lam, y_source, real_pred) {

  p_td <- net$head_from_embedding(h_td)$mu
  p_sd <- net$head_from_embedding(h_sd)$mu
  0.5 * (torch_mean((p_td - (lam * real_pred + (1 - lam) * y_source))$pow(2)) +
         torch_mean((p_sd - ((1 - lam) * real_pred + lam * y_source))$pow(2)))
}


# Cohort shift similarity, label-free, read once at the end of the warm-up. For every real sample: shift = log1p(real)
# minus the mean log1p of the n_neighbours pseudobulks whose composition is closest to the sample's pseudo-label (current
# network), on the n_genes genes that vary most across the real samples. Per sample: median correlation of its shift with
# the other samples' shifts; returned: the median over samples. High = homogeneous cohort (the samples share one shift),
# low = heterogeneous cohort. Fewer than three real samples count as homogeneous (1).
#' Estimate target-cohort shift similarity
#'
#' Compares target log-expression shifts from nearby pseudobulk compositions
#' on variable target genes. Cohorts with fewer than three samples return one.
#'
#' @return The median of per-sample median shift correlations.
#' @keywords internal
#' @md
#' @noRd
quasar_cohort_shift_similarity <- function(net, X, Y, X_target, X_target_t, n_genes = 2000L, n_neighbours = 20L) {

  n_t <- nrow(X_target)
  if (n_t < 3L) {
    return(1)
  }
  net$eval()
  pl <- as.matrix(with_no_grad(net(X_target_t)$C)$cpu())
  net$train()

  lT <- log1p(X_target)
  lS <- log1p(X)
  g  <- order(-apply(lT, 2, stats::var))[seq_len(min(as.integer(n_genes), ncol(lT)))]
  lT <- lT[, g, drop = FALSE]
  lS <- lS[, g, drop = FALSE]
  nn <- min(as.integer(n_neighbours), nrow(Y))

  delta <- vapply(seq_len(n_t), function(j) {
    d <- rowSums((Y - matrix(pl[j, ], nrow(Y), ncol(Y), byrow = TRUE))^2)
    lT[j, ] - colMeans(lS[order(d)[seq_len(nn)], , drop = FALSE])
  }, numeric(length(g)))

  cc <- stats::cor(delta)
  diag(cc) <- NA
  stats::median(apply(cc, 1, stats::median, na.rm = TRUE))
}


# Squared grand-mean embedding distance ((mean(emb_A) - mean(emb_B))^2 over all entries; OmicsTweezer's grand-mean gap,
# squared so that its gradient fades once the gap is closed), used on the three legs of the MixUp chain
# pseudobulk <-> source-dominant mix <-> target-dominant mix <-> real.
#' Calculate embedding alignment along the mixing chain
#'
#' Averages squared differences in grand-mean embeddings for the source,
#' mixed, and target links.
#'
#' @return A scalar alignment-loss tensor.
#' @keywords internal
#' @md
#' @noRd
quasar_ot_chain <- function(h_src, h_sd, h_td, h_target) {

  gm <- function(a, b) (a$mean() - b$mean())$pow(2)

  (gm(h_src, h_sd) + gm(h_td, h_target) + gm(h_td, h_sd)) / 3
}


#' Format a training progress line
#'
#' Combines iteration, epoch, loss, progress, and elapsed time for display.
#'
#' @return A formatted character string.
#' @keywords internal
#' @md
#' @noRd
quasar_status_line <- function(label, local_step, local_steps, global_step, n_steps,
                               epoch, n_epochs, total_loss, start_time) {

  percent <- 100 * local_step / local_steps

  paste(
    sprintf("%s%s%s", quasar_colors$label, label, quasar_colors$reset),
    quasar_progress_bar(percent),
    sprintf("%5.1f%%", percent),
    quasar_format_kv("iter", sprintf("%d/%d", global_step, n_steps), "%s"),
    quasar_format_kv("epoch", sprintf("%d/%d", epoch, n_epochs), "%s"),
    quasar_format_kv("loss", total_loss, "%.4f"),
    sprintf("%s%s%s", quasar_colors$time, quasar_elapsed(start_time), quasar_colors$reset),
    sep = "  "
  )
}


#' Fit one QUASAR network member
#'
#' Internal training engine used by \code{\link[=quasar_train]{quasar_train()}} and bootstrap refits. Stores
#' loss histories and optional checkpoint states for resuming the final phase.
#'
#' @inheritParams quasar_train
#' @param proportions Samples-by-cell-types training proportions, in pseudobulk
#'   column order, with nonnegative entries and positive row sums.
#' @param encoder_dims,predictor_dims Hidden-layer widths for encoder and predictor.
#' @param encoder_dropouts,predictor_dropouts Dropout probabilities for those layers.
#' @param status_label Label shown in progress output.
#' @param step_offset Number of completed iterations when resuming training.
#' @param init_state Optional network state dictionary.
#' @param init_opt_state Optional Adam optimizer state.
#' @param init_ema_state Optional moving-average teacher state.
#' @param init_sf_state Optional schedule-free optimizer state.
#' @param save_checkpoint Save states at the start of the bootstrap-refit phase.
#' @param init_anchor_mode Optional saved cohort decision: "first" uses the first
#'   target as anchor, while the alternative uses all target samples.
#' @return A member list with net, optimizer, losses, loss_histories, checkpoint
#'   states, schedule, device, train_args, and cohort-alignment diagnostics.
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
#' member <- quasar:::quasar_fit_member(
#'   pseudobulk = norm$pseudobulk_norm,
#'   proportions = training$ground_truth_proportions,
#'   target_unlabeled = norm$target_norm
#' )
#' }
#' @keywords internal
#' @md
#' @noRd
quasar_fit_member <- function(pseudobulk,
                              proportions,
                              n_steps = 7500L,
                              n_epochs = NULL,
                              encoder_dims = c(512, 256),
                              encoder_dropouts = c(0, 0),
                              predictor_dims = c(128, 64),
                              predictor_dropouts = c(0, 0),
                              lr = 1e-4,
                              batch_size = 64L,
                              shuffle_buffer = 1000L,
                              device = NULL,
                              verbose = 1,
                              status_label = "member",
                              retrain_fraction = 0.30,
                              step_offset = 0L,
                              init_state = NULL,
                              init_opt_state = NULL,
                              init_ema_state = NULL,
                              init_sf_state = NULL,
                              save_checkpoint = TRUE,
                              log_every = 25L,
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
                              mixup_heterogeneity_threshold = 0.80,
                              init_anchor_mode = NULL) {

  verbose       <- as.numeric(verbose)
  batch_size    <- as.integer(batch_size)
  step_offset   <- as.integer(step_offset)
  mixup_lambdas <- quasar_resolve_mixup_lambdas(mixup_lambdas)

  if (!quasar_is_scalar(mixup_ema_decay) || mixup_ema_decay < 0 || mixup_ema_decay >= 1) {
    stop("mixup_ema_decay must lie in [0, 1)")
  }
  if (!quasar_is_scalar(mixup_ema_warmup_decay) || mixup_ema_warmup_decay < 0 || mixup_ema_warmup_decay >= 1) {
    stop("mixup_ema_warmup_decay must lie in [0, 1)")
  }
  if (!is.logical(alignment) || length(alignment) != 1L || is.na(alignment)) {
    stop("alignment must be TRUE or FALSE")
  }
  mixup_target <- match.arg(mixup_target, c("student", "teacher"))
  if (!quasar_is_scalar(mixup_heterogeneity_threshold)) {
    stop("mixup_heterogeneity_threshold must be a single number")
  }

  device <- quasar_resolve_device(device)


  X <- t(as.matrix(pseudobulk))
  Y <- as.matrix(proportions)

  if (nrow(X) < 1L) {
    stop("Training data must be nonempty")
  }
  if (nrow(X) != nrow(Y)) {
    stop("Expression and composition sample counts differ")
  }
  if (any(!is.finite(X)) || any(!is.finite(Y))) {
    stop("Training matrices must be finite")
  }
  if (any(Y < 0)) {
    stop("Compositions must be nonnegative")
  }

  mass <- rowSums(Y)
  if (any(mass <= 0)) {
    stop("Every composition must have positive mass")
  }
  Y <- Y / mass

  sched   <- quasar_resolve_schedule(n_steps, n_epochs, nrow(X), batch_size)
  n_steps <- sched$n_steps

  quasar_validate_training(encoder_dims, encoder_dropouts, predictor_dims, predictor_dropouts,
                           n_steps, batch_size, shuffle_buffer, step_offset)

  quasar_validate_method(mixup_lambda_on, mixup_lambda_off, mixup_lambdas, mixup_warmup, retrain_fraction,
                         ot_weight)
  if (!quasar_is_scalar(precision_weight) || precision_weight < 0) {
    stop("precision_weight must be a nonnegative number")
  }


  use_mixup <- !is.null(target_unlabeled)

  mixup_steps <- quasar_mixup_steps(n_steps, mixup_warmup, 1 - retrain_fraction)

  X_target <- NULL
  if (!is.null(target_unlabeled)) {
    X_target <- quasar_align_target(target_unlabeled, rownames(pseudobulk), ncol(X))
  }

  n_target <- if (use_mixup) nrow(X_target) else 0L

  # Domain alignment and its gate.
  # - OT chain (squared OmicsTweezer grand-mean distance) on pseudobulk <-> source-dominant mix <-> target-dominant mix
  #   <-> real, weight ot_weight.
  # - Gate = the heterogeneity rule: at the first MixUp step the cohort shift similarity decides once for both the MixUp
  #   real side and the alignment. Homogeneous cohort (similarity >= mixup_heterogeneity_threshold): first real sample in
  #   every mix and alignment ON from that step; heterogeneous cohort: all real samples and alignment OFF. A refit keeps the
  #   member's decision.
  # - The gate also sets the MixUp mixing share: lambda ~ U(mixup_lambda_on) when the alignment is on, U(mixup_lambda_off)
  #   when it is off.
  # Mix shares and real rows for steps without MixUp come from their own R stream, so the training stream is unchanged.
  # alignment = FALSE switches the OT chain off; the MixUp then draws lambda from mixup_lambda_off.
  use_ot    <- use_mixup && alignment && ot_weight > 0
  gate_open <- if (is.null(init_anchor_mode)) NA else alignment && identical(init_anchor_mode, "first")
  if (use_ot) {
    had <- exists(".Random.seed", envir = .GlobalEnv)
    old <- if (had) get(".Random.seed", envir = .GlobalEnv) else NULL
    set.seed(20261106L)
    own_u   <- stats::runif(n_steps)
    own_idx <- matrix(sample.int(n_target, n_steps * batch_size, replace = TRUE), n_steps, batch_size)
    if (had) assign(".Random.seed", old, envir = .GlobalEnv) else rm(".Random.seed", envir = .GlobalEnv)
  }

  X_t        <- torch_tensor(X, dtype = torch_float32(), device = device)
  Y_t        <- torch_tensor(Y, dtype = torch_float32(), device = device)
  X_norm_t   <- quasar_norm_per_batch(X_t)
  X_target_t <- if (is.null(X_target)) NULL else torch_tensor(X_target, dtype = torch_float32(), device = device)


  net <- quasar_net(
    input_dim          = ncol(X),
    output_dim         = ncol(Y),
    encoder_dims       = encoder_dims,
    encoder_dropouts   = encoder_dropouts,
    predictor_dims     = predictor_dims,
    predictor_dropouts = predictor_dropouts
  )
  net$to(device = device)

  if (!is.null(init_state)) {
    net$load_state_dict(init_state)
  }

  # EMA teacher for the MixUp targets, tracked from the first step. It is built without drawing from the
  # torch RNG, so the student's training stream is unchanged.
  teacher <- NULL
  if (use_mixup) {
    rng_state <- torch_get_rng_state()
    teacher   <- quasar_net(
      input_dim          = ncol(X),
      output_dim         = ncol(Y),
      encoder_dims       = encoder_dims,
      encoder_dropouts   = encoder_dropouts,
      predictor_dims     = predictor_dims,
      predictor_dropouts = predictor_dropouts
    )
    torch_set_rng_state(rng_state)

    teacher$to(device = device)
    teacher$load_state_dict(if (is.null(init_ema_state)) net$state_dict() else init_ema_state)
    for (prm in teacher$parameters) {
      prm$requires_grad_(FALSE)
    }
    teacher$eval()
  }

  optimizer <- optim_adam(net$parameters, lr = lr, eps = 1e-7)

  if (!is.null(init_opt_state)) {
    loaded <- try(optimizer$load_state_dict(init_opt_state), silent = TRUE)
    if (inherits(loaded, "try-error")) {
      warning("could not restore the optimizer state; the refit starts with a fresh optimizer")
    }
  }

  net$train()

  sampler <- if (sched$mode == "epoch") {
    quasar_epoch_sampler(nrow(X))
  } else {
    quasar_stream_sampler(nrow(X), shuffle_buffer)
  }


  local_steps     <- n_steps - step_offset
  checkpoint_step <- if (isTRUE(save_checkpoint) && retrain_fraction > 0) {
    max(1L, floor(n_steps * (1 - retrain_fraction)))
  } else {
    NA_integer_
  }

  checkpoint_state       <- NULL
  checkpoint_opt_state   <- NULL
  checkpoint_ema_state   <- NULL
  checkpoint_sf_state    <- NULL
  # Real side of the MixUp and alignment gate, decided once at the first MixUp step from the cohort shift similarity:
  # homogeneous cohort (similarity >= mixup_heterogeneity_threshold) -> the first real sample in every mix (as in DISSECT,
  # test_in_mix = 1) and alignment on; heterogeneous cohort -> a random real sample per mix (all samples) and alignment off.
  # A refit keeps the member's decision.
  anchor_mode       <- init_anchor_mode
  anchor_similarity <- NULL

  # Optimizer after the warm-up: Schedule-Free AdamW (Defazio et al., NeurIPS 2024; r = 0, no weight decay, constant lr).
  # The parameters hold the gradient point y = (1 - beta1) z + beta1 x; z is the base iterate, x its running average
  # (c_t = lr^2 / sum lr^2, uniform for a constant lr) and the prediction model. Second moments start fresh at the end of the
  # warm-up (bias-corrected). The warm-up itself uses Adam. A refit continues from the checkpointed state.
  sf_start <- mixup_steps$warmup_step
  sf_beta1 <- 0.9
  sf_beta2 <- 0.999
  sf_eps   <- 1e-8
  sf_state <- if (is.null(init_sf_state)) NULL else list(
    k = init_sf_state$k, lr2 = init_sf_state$lr2,
    z = lapply(init_sf_state$z, function(x) x$detach()$clone()$to(device = device)),
    x = lapply(init_sf_state$x, function(x) x$detach()$clone()$to(device = device)),
    v = lapply(init_sf_state$v, function(x) x$detach()$clone()$to(device = device)))


  history_names <- c("total_loss", "nll_loss", "kl_loss", "efd_nll", "precision_reg", "a0_mean", "pcc",
                     "mixup_consistency", "mixup_weight", "ot_alignment")
  history_device   <- torch_zeros(c(local_steps, length(history_names)), dtype = torch_float32(), device = device)
  mix_coef_history <- rep(NA_real_, local_steps)

  zero_t <- torch_tensor(0, dtype = torch_float32(), device = device)

  total_epochs <- max(1L, as.integer(ceiling(n_steps * batch_size / nrow(X))))
  draw         <- quasar_status_block()
  start_time   <- Sys.time()


  for (local_step in seq_len(local_steps)) {

    global_step <- step_offset + local_step


    idx      <- sampler(batch_size)
    xs_raw   <- X_t[idx, , drop = FALSE]
    xb       <- X_norm_t[idx, ]
    yb       <- Y_t[idx, ]

    lambda_mix <- if (use_mixup) quasar_mixup_lambda(global_step, mixup_steps, mixup_lambdas) else 0
    need_real  <- lambda_mix > 0 || (use_ot && isTRUE(gate_open))

    if (lambda_mix > 0) {
      u_now <- stats::runif(1)
      t_idx <- sample.int(n_target, length(idx), replace = TRUE)
    } else if (need_real) {
      u_now <- own_u[global_step]
      t_idx <- own_idx[global_step, seq_along(idx)]
    }


    optimizer$zero_grad()

    h_src <- net$encode_normalized(xb)
    sup   <- quasar_supervised_loss(net, h_src, yb, precision_weight = precision_weight)
    p     <- sup$p

    kl_loss       <- sup$kl
    efd_nll       <- sup$efd_nll
    precision_reg <- sup$precision_reg
    nll           <- kl_loss + efd_nll + precision_reg

    total <- nll


    mix_loss   <- zero_t
    mix_weight <- zero_t
    ot_loss    <- zero_t

    if (need_real) {
      # real draws
      if (lambda_mix > 0 && is.null(anchor_mode)) {
        anchor_similarity <- quasar_cohort_shift_similarity(net, X, Y, X_target, X_target_t)
        anchor_mode       <- if (anchor_similarity < mixup_heterogeneity_threshold) "all" else "first"
        gate_open         <- alignment && anchor_mode == "first"
        if (verbose >= 1) {
          message(sprintf("\n%s: cohort shift similarity %.3f (threshold %.2f) -> MixUp with %s, alignment %s", status_label,
                          anchor_similarity, mixup_heterogeneity_threshold,
                          if (anchor_mode == "all") "all real samples" else "the first real sample",
                          if (use_ot && gate_open) "ON" else "OFF"))
        }
      }
      if (lambda_mix > 0 && identical(anchor_mode, "first")) {
        x_target <- X_target_t[rep(1L, length(t_idx)), , drop = FALSE]
      } else {
        x_target <- X_target_t[t_idx, , drop = FALSE]
      }

      h_target <- NULL
      if (use_ot && isTRUE(gate_open)) {
        h_target <- net$encode_normalized(quasar_norm_per_batch(x_target))
      }

      ot_on     <- use_ot && isTRUE(gate_open)
      lam_range <- if (!alignment || isFALSE(gate_open)) mixup_lambda_off else mixup_lambda_on
      lam       <- lam_range[[1]] + (lam_range[[2]] - lam_range[[1]]) * u_now

      if (ot_on || lambda_mix > 0) {
        # target-dominant (share lam of the real sample) and source-dominant (share 1 - lam) mixes, paired with the
        # supervised batch's pseudobulks at the same positions
        h_td <- net$encode_normalized(quasar_norm_per_batch(lam * x_target + (1 - lam) * xs_raw))
        h_sd <- net$encode_normalized(quasar_norm_per_batch((1 - lam) * x_target + lam * xs_raw))

        if (ot_on) {
          ot_loss <- quasar_ot_chain(h_src, h_sd, h_td, h_target)
          total   <- total + ot_weight * ot_loss
        }

        if (lambda_mix > 0) {
          mix_coef_history[local_step] <- lam

          if (mixup_target == "student") {
            # the student's own reading of the real sample, with gradient
            f_real   <- net$head_from_embedding(net$encode_normalized(quasar_norm_per_batch(x_target)))$mu
            mix_loss <- quasar_dual_mixup_student(net, h_td, h_sd, lam, y_source = yb, real_pred = f_real)
          } else {
            # the EMA teacher's reading of the real draws (no gradient)
            mu_t <- with_no_grad(teacher$forward_normalized(quasar_norm_per_batch(x_target))$mu)
            mix_loss <- quasar_dual_mixup_consistency(net, h_td, h_sd, lam, y_source = yb, teacher_target = mu_t)
          }
          total    <- total + lambda_mix * mix_loss
        }
      }
    }


    total$backward()

    if (global_step > sf_start) {
      with_no_grad({
        prm_sf <- net$parameters
        if (is.null(sf_state)) {
          sf_state <- list(k = 0L, lr2 = 0, z = lapply(prm_sf, function(p) p$detach()$clone()),
                           x = lapply(prm_sf, function(p) p$detach()$clone()),
                           v = lapply(prm_sf, function(p) torch_zeros_like(p)))
        }
        sf_state$k   <- sf_state$k + 1L
        sf_state$lr2 <- sf_state$lr2 + lr^2
        c_sf <- lr^2 / sf_state$lr2
        bc2  <- 1 - sf_beta2^sf_state$k
        for (i in seq_along(prm_sf)) {
          g <- prm_sf[[i]]$grad
          if (is.null(g) || !g$numel()) next
          sf_state$v[[i]]$mul_(sf_beta2)$add_(g$pow(2) * (1 - sf_beta2))
          sf_state$z[[i]]$sub_(g / ((sf_state$v[[i]] / bc2)$sqrt() + sf_eps) * lr)
          sf_state$x[[i]]$mul_(1 - c_sf)$add_(sf_state$z[[i]] * c_sf)
          prm_sf[[i]]$copy_(sf_state$z[[i]] * (1 - sf_beta1) + sf_state$x[[i]] * sf_beta1)
        }
      })
    } else {
      optimizer$step()
    }

    if (!is.null(teacher)) {
      # Mean Teacher schedule: a fast EMA during the warm-up (the teacher sheds the random initial weights and tracks the
      # student, so its readings are current when they first become MixUp targets), the slow EMA afterwards
      ema_d <- if (global_step <= mixup_steps$warmup_step) mixup_ema_warmup_decay else mixup_ema_decay
      with_no_grad({
        tp <- teacher$parameters
        sp <- net$parameters
        for (i in seq_along(sp)) {
          tp[[i]]$mul_(ema_d)$add_(sp[[i]]$detach() * (1 - ema_d))
        }
      })
    }


    values <- list(
      total_loss        = total,
      nll_loss          = nll,
      kl_loss           = kl_loss,
      efd_nll           = efd_nll,
      precision_reg     = precision_reg,
      a0_mean           = p$a0$mean(),
      pcc               = quasar_correlation(p$mu, yb)$mean(),
      mixup_consistency = mix_loss,
      mixup_weight      = mix_weight,
      ot_alignment      = ot_loss
    )

    packed <- torch_cat(lapply(history_names, function(nm) values[[nm]]$detach()$reshape(1)), dim = 1)
    history_device[local_step, ] <- packed


    if (!is.na(checkpoint_step) && global_step == checkpoint_step) {
      checkpoint_state     <- lapply(net$state_dict(), function(x) x$clone())
      checkpoint_opt_state <- tryCatch(quasar_clone_tree(optimizer$state_dict()), error = function(e) NULL)
      checkpoint_ema_state <- if (is.null(teacher)) NULL else lapply(teacher$state_dict(), function(x) x$clone())
      checkpoint_sf_state  <- if (is.null(sf_state)) NULL else list(
        k = sf_state$k, lr2 = sf_state$lr2, z = lapply(sf_state$z, function(x) x$clone()),
        x = lapply(sf_state$x, function(x) x$clone()), v = lapply(sf_state$v, function(x) x$clone()))
    }


    if (verbose >= 1 && (local_step == 1L || local_step %% log_every == 0L || local_step == local_steps)) {
      epoch <- max(1L, as.integer(ceiling(global_step * batch_size / nrow(X))))
      draw(quasar_status_line(status_label, local_step, local_steps, global_step, n_steps,
                              epoch, total_epochs, total$item(), start_time))
    }
  }


  # The Schedule-Free average x is the member's prediction network.
  net_student <- NULL
  if (!is.null(sf_state)) {
    with_no_grad({ pp <- net$parameters; for (i in seq_along(pp)) pp[[i]]$copy_(sf_state$x[[i]]) })
  }


  history_matrix <- as.matrix(history_device$cpu())
  loss_histories <- c(
    setNames(lapply(seq_along(history_names), function(j) history_matrix[, j]), history_names),
    list(mix_coef = mix_coef_history)
  )


  train_args <- list(
    n_steps              = n_steps,
    n_epochs             = NULL,
    encoder_dims         = encoder_dims,
    encoder_dropouts     = encoder_dropouts,
    predictor_dims       = predictor_dims,
    predictor_dropouts   = predictor_dropouts,
    lr                   = lr,
    batch_size           = batch_size,
    shuffle_buffer       = shuffle_buffer,
    log_every            = log_every,
    status_label         = status_label,
    target_unlabeled     = target_unlabeled,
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
    mixup_heterogeneity_threshold = mixup_heterogeneity_threshold,
    init_anchor_mode     = anchor_mode
  )

  list(
    anchor_mode            = anchor_mode,
    anchor_similarity      = anchor_similarity,
    gate_open              = gate_open,
    net                    = net,
    net_student            = net_student,
    optimizer              = optimizer,
    losses                 = loss_histories$total_loss,
    loss_histories         = loss_histories,
    checkpoint_state       = checkpoint_state,
    checkpoint_opt_state   = checkpoint_opt_state,
    checkpoint_ema_state   = checkpoint_ema_state,
    checkpoint_sf_state    = checkpoint_sf_state,
    checkpoint_step      = checkpoint_step,
    n_steps              = n_steps,
    local_steps          = local_steps,
    step_offset          = step_offset,
    retrain_fraction     = retrain_fraction,
    schedule             = sched,
    device               = device,
    train_args           = train_args
  )
}
