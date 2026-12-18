#' Get the first matching slot from a list
#'
#' @param obj A named list.
#' @param candidates Character vector of candidate slot names, in priority order.
#'
#' @return The first matching element, or `NULL` if none match.
#' @md
#' @noRd
#' @keywords internal
qz_get <- function(obj, candidates) {
  hit <- intersect(candidates, names(obj))
  if (length(hit)) obj[[hit[1]]] else NULL
}

#' Coerce a ground-truth argument to a numeric matrix
#'
#' Accepts a matrix, a data frame, or a bulk object carrying the proportions in
#' a named element. `as.matrix()` on a list returns a list-matrix, which fails
#' later in `colSums()`, so the element is extracted first.
#'
#' @param x Ground truth, or an object holding it.
#' @param what Label used in error messages.
#'
#' @return A numeric matrix, samples x cell types.
#' @md
#' @noRd
#' @keywords internal
picp_as_gt <- function(x, what = "gt") {

  if (is.null(x)) return(NULL)

  if (is.list(x) && !is.data.frame(x)) {

    inner <- qz_get(
      x,
      c(
        "ground_truth_proportions",
        "gt_prop",
        "proportions",
        "cell_proportions",
        "gt"
      )
    )

    if (is.null(inner)) {
      stop(
        "`", what, "` is a list with no recognisable proportions. ",
        "Expected one of: ground_truth_proportions, gt_prop, proportions, ",
        "cell_proportions, gt. Present: ",
        paste(names(x), collapse = ", ")
      )
    }

    x <- inner
  }

  m <- as.matrix(x)

  if (!is.numeric(m)) {
    storage.mode(m) <- "double"
  }

  m
}

#' Orient and align a matrix against a ground-truth matrix
#'
#' Transposes `mat` if cell types sit on rows, then subsets both matrices to
#' their shared samples and to the cell types of `gt`.
#'
#' @param mat Matrix to align (mean, sd or variance).
#' @param gt Ground-truth matrix, samples x cell types.
#' @param nm Name used in error messages.
#'
#' @return A list with `mat` and `gt`, both aligned.
#' @md
#' @noRd
#' @keywords internal
picp_align_pair <- function(mat, gt, nm) {
  mat <- as.matrix(mat)
  ct  <- colnames(gt)
  if (!all(ct %in% colnames(mat))) {
    if (all(ct %in% rownames(mat))) mat <- t(mat)
    else stop("`", nm, "`: cell types not found on either axis.")
  }
  if (is.null(rownames(mat))) {
    if (nrow(mat) == nrow(gt)) rownames(mat) <- rownames(gt)
    else stop("`", nm, "`: no sample names and row count does not match gt.")
  }
  samp <- intersect(rownames(gt), rownames(mat))
  if (!length(samp)) stop("`", nm, "`: no shared samples with ground truth.")
  list(mat = mat[samp, ct, drop = FALSE], gt = gt[samp, ct, drop = FALSE])
}

#' Smallest desired level whose symmetric interval contains the truth
#'
#' Computes \code{r = 2 * F(abs(gt - mean) / sd) - 1}, the smallest desired level
#' whose interval `mean +/- q(level) * sd` already covers `gt`, where `F` is
#' the Student t CDF with `df` degrees of freedom (`df = Inf` is the normal).
#' Estimated coverage at desired level `c` is therefore `mean(r <= c)`; at
#' `c = 0.95` this is identical to checking `|gt - mean| <= qt(0.975, df) * sd`.
#'
#' @param mean_m,sd_m,gt_m Aligned matrices of equal dimension.
#' @param df Degrees of freedom of the t distribution.
#'
#' @return A matrix of `r` values in `[0, 1]`.
#' @md
#' @noRd
#' @keywords internal
picp_r_gaussian <- function(mean_m, sd_m, gt_m, df = Inf) {
  tstat <- abs(gt_m - mean_m) / sd_m
  r <- 2 * stats::pt(tstat, df = df) - 1
  zero <- !is.na(sd_m) & sd_m == 0
  r[which(zero & gt_m == mean_m)] <- 0
  r[which(zero & gt_m != mean_m)] <- 1
  r
}

#' Probability integral transform from posterior draws
#'
#' @param draws Numeric array `[draws, samples, cell types]`.
#' @param gt_m Ground-truth matrix, samples x cell types.
#'
#' @return A matrix of PIT values in `[0, 1]`.
#' @md
#' @noRd
#' @keywords internal
picp_pit_from_draws <- function(draws, gt_m) {
  n <- dim(draws)[1]; S <- dim(draws)[2]; C <- dim(draws)[3]
  if (!all(c(S, C) == dim(gt_m)))
    stop("`draws` dims (draws x samples x cell types) do not match gt.")
  u <- matrix(NA_real_, S, C, dimnames = dimnames(gt_m))
  for (j in seq_len(C)) {
    dj <- draws[, , j]
    g  <- matrix(gt_m[, j], n, S, byrow = TRUE)
    u[, j] <- (colSums(dj < g) + 0.5 * colSums(dj == g)) / n
  }
  u
}

#' Does a QUASAR fit carry the per-member fields for Monte Carlo draws?
#'
#' @param f A QUASAR fit.
#'
#' @return `TRUE` for an ensemble of at least two members with all fields.
#' @md
#' @noRd
#' @keywords internal
picp_has_mc <- function(f) {
  n_members <- if (!is.null(f$pred_per_member)) length(f$pred_per_member) else 1L
  mc_fields <- c("pred_per_member", "pred_retrain_per_member",
                 "a0_per_member", "dirvar_per_member")
  n_members >= 2L &&
    all(vapply(mc_fields, function(nm) !is.null(f[[nm]]) && length(f[[nm]]) > 0,
               logical(1)))
}

#' Zero floor of a predictive distribution
#'
#' A truth at or below `rel` times the predicted mean counts as zero. This is
#' the relative floor `quasar()` applies to `pi_lower`; it is never below 0.
#'
#' @param mean_m Matrix of predicted means.
#' @param rel Relative floor.
#'
#' @return A matrix of floor values.
#' @md
#' @noRd
#' @keywords internal
picp_zero_floor <- function(mean_m, rel) {
  pmax(rel * as.matrix(mean_m), 0)
}

#' Point mass at zero of posterior draws
#'
#' @param draws Numeric array `[draws, samples, cell types]`.
#' @param floor_m Matrix of floor values, samples x cell types.
#'
#' @return A matrix with the share of draws at or below the floor.
#' @md
#' @noRd
#' @keywords internal
picp_zero_mass_from_draws <- function(draws, floor_m) {
  n <- dim(draws)[1]; S <- dim(draws)[2]; C <- dim(draws)[3]
  p <- matrix(NA_real_, S, C, dimnames = dimnames(floor_m))
  for (j in seq_len(C)) {
    dj <- matrix(draws[, , j], n, S)
    fl <- matrix(floor_m[, j], n, S, byrow = TRUE)
    p[, j] <- colSums(dj <= fl) / n
  }
  p
}

#' Coverage credit of a true zero under a point mass at zero
#'
#' A truth inside a point mass `p` cannot be ranked against the draws it is
#' tied with, so its probability integral transform is spread evenly over
#' `[0, p]` (the randomized PIT). The central interval at level `c` covers the
#' PIT range `[(1 - c) / 2, (1 + c) / 2]`, so the expected coverage is the
#' share of `[0, p]` inside that range. Without a point mass (`p = 0`) the PIT
#' is 0 and the truth is covered only at level 1.
#'
#' @param p Point mass at zero, in `[0, 1]`.
#' @param level Desired coverage level.
#'
#' @return A vector of credits in `[0, 1]`.
#' @md
#' @noRd
#' @keywords internal
picp_atom_credit <- function(p, level) {
  lo  <- (1 - level) / 2
  hi  <- (1 + level) / 2
  out <- pmax(0, pmin(p, hi) - lo) / p
  out[p <= 0] <- as.numeric(level >= 1)
  out
}

#' Point mass for truths at zero, NA elsewhere
#'
#' @param p_mat Point mass at zero of each predictive distribution.
#' @param gt_m Ground-truth matrix.
#' @param floor_m Matrix of floor values.
#'
#' @return `p_mat` where the truth lies at or below the floor, `NA` elsewhere.
#' @md
#' @noRd
#' @keywords internal
picp_atom_mat <- function(p_mat, gt_m, floor_m) {
  atom <- is.finite(gt_m) & is.finite(floor_m) & is.finite(p_mat) & gt_m <= floor_m
  out  <- matrix(NA_real_, nrow(gt_m), ncol(gt_m), dimnames = dimnames(gt_m))
  out[atom] <- p_mat[atom]
  out
}

#' Count non-finite values per cell type
#'
#' @param method Method label.
#' @param r_mat Matrix of `r` values.
#' @param gt_m,mean_m,sd_m Optional source matrices, used to attribute the
#'   missingness to ground truth, mean or sd.
#'
#' @return A data frame with one row per cell type.
#' @md
#' @noRd
#' @keywords internal
picp_na_diag <- function(method, r_mat, gt_m = NULL, mean_m = NULL, sd_m = NULL) {
  ct <- colnames(r_mat)
  if (is.null(ct)) ct <- paste0("C", seq_len(ncol(r_mat)))
  cnt <- function(m) if (is.null(m)) rep(NA_integer_, length(ct))
                     else as.integer(colSums(!is.finite(m)))
  data.frame(
    method    = method,
    cell_type = ct,
    n         = nrow(r_mat),
    na_gt     = cnt(gt_m),
    na_mean   = cnt(mean_m),
    na_sd     = cnt(sd_m),
    affected  = as.integer(colSums(!is.finite(r_mat))),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' Count non-finite ground-truth values for interval-function methods
#'
#' @param method Method label.
#' @param gt_m Ground-truth matrix.
#'
#' @return A data frame with one row per cell type.
#' @md
#' @noRd
#' @keywords internal
picp_grid_diag <- function(method, gt_m) {
  ct <- colnames(gt_m)
  if (is.null(ct)) ct <- paste0("C", seq_len(ncol(gt_m)))
  data.frame(method = method, cell_type = ct, n = nrow(gt_m),
             na_gt = as.integer(colSums(!is.finite(gt_m))),
             na_mean = NA_integer_, na_sd = NA_integer_,
             affected = as.integer(colSums(!is.finite(gt_m))),
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Turn one method specification into r values or a grid spec
#'
#' @param spec A method specification: `mean` plus `sd`/`var` (and optionally
#'   `df` for a t interval), or `draws`, or `interval_fn`; optionally its own
#'   `gt`.
#' @param shared_gt Ground truth used when `spec$gt` is absent.
#' @param method_name Method label used in messages.
#' @param zero_handling `"point_mass"` or `"hit"`.
#' @param zero_floor Relative zero floor, see \code{\link[=quasar_picp_curve]{quasar_picp_curve()}}.
#' @param width Also build `width_fn`, the interval width at a level.
#' @param levels Desired levels (needed for the draw quantiles when `width`).
#'
#' @return A list with `kind = "r"` (`r_mat`, `p_mat`, `diag`, `width_fn`) or
#'   `kind = "grid"` (`fn`, `gt`, `mean`). `p_mat` holds the point mass at zero
#'   where the truth is zero and `NA` elsewhere; it is all `NA` under `"hit"`.
#'   `width_fn` is `NULL` unless `width = TRUE`.
#' @md
#' @noRd
#' @keywords internal
picp_build <- function(spec, shared_gt, method_name,
                       zero_handling = "point_mass", zero_floor = 0.01,
                       width = FALSE, levels = NULL) {

  point_mass <- identical(zero_handling, "point_mass")

  gt_src <- if (is.null(spec$gt)) shared_gt else spec$gt
  if (is.null(gt_src))
    stop("No ground truth for method '", method_name, "'. Provide `gt`.")
  gt_m <- as.matrix(gt_src)
  if (is.null(colnames(gt_m)) && !is.null(spec$mean))
    colnames(gt_m) <- colnames(as.matrix(spec$mean))

  has_mean <- !is.null(spec$mean)
  var_in   <- if (is.null(spec$var)) spec$variance else spec$var

  if (has_mean && (!is.null(spec$sd) || !is.null(var_in))) {
    am  <- picp_align_pair(spec$mean, gt_m, paste0(method_name, "$mean"))
    gtA <- am$gt; mean_m <- am$mat
    if (!is.null(spec$sd)) {
      sd_m <- picp_align_pair(spec$sd, gtA, paste0(method_name, "$sd"))$mat
    } else {
      v <- picp_align_pair(var_in, gtA, paste0(method_name, "$var"))$mat
      sd_m <- sqrt(pmax(v, 0))
    }
    df    <- if (is.null(spec$df)) Inf else spec$df
    r_mat <- picp_r_gaussian(mean_m, sd_m, gtA, df)
    p_mat <- matrix(NA_real_, nrow(gtA), ncol(gtA), dimnames = dimnames(gtA))
    if (point_mass) {
      # The normal (or t) mass below the floor is the point mass at zero: the
      # distribution censored at the floor, which is what clipping the lower
      # bound at 0 does to a mean +/- z * sd interval.
      floor_m <- picp_zero_floor(mean_m, zero_floor)
      p0 <- stats::pt((floor_m - mean_m) / sd_m, df = df)
      sd0 <- !is.na(sd_m) & sd_m == 0
      p0[sd0] <- as.numeric(mean_m[sd0] <= floor_m[sd0])
      p_mat <- picp_atom_mat(p0, gtA, floor_m)
    }
    # Width of mean +/- q * sd clipped to [0, 1], as quasar() clips ci_lower /
    # ci_upper and as interval methods for proportions report them.
    width_fn <- if (isTRUE(width)) function(level) {
      q <- stats::qt((1 + level) / 2, df = df)
      w <- pmin(mean_m + q * sd_m, 1) - pmax(mean_m - q * sd_m, 0)
      w[which(!is.na(sd_m) & sd_m == 0)] <- 0
      w
    } else NULL
    return(list(kind     = "r",
                r_mat    = r_mat,
                p_mat    = p_mat,
                width_fn = width_fn,
                diag     = picp_na_diag(method_name, r_mat, gtA, mean_m, sd_m)))
  }

  if (!is.null(spec$draws)) {
    dr <- spec$draws
    if (is.list(dr)) dr <- simplify2array(dr)
    dr <- as.array(dr)
    if (length(dim(dr)) != 3)
      stop("`", method_name, "$draws` must be a 3D array [draws, samples, cells] ",
           "or a list of sample x cell matrices.")
    if (isTRUE(spec$draws_last)) dr <- aperm(dr, c(3, 1, 2))
    u <- picp_pit_from_draws(dr, gt_m)
    r_mat <- abs(2 * u - 1)
    p_mat <- matrix(NA_real_, nrow(gt_m), ncol(gt_m), dimnames = dimnames(gt_m))
    if (point_mass) {
      # Share of draws at or below the floor, the floor taken from the draw mean.
      draw_mean <- matrix(apply(dr, c(2, 3), mean, na.rm = TRUE),
                          nrow(gt_m), ncol(gt_m), dimnames = dimnames(gt_m))
      floor_m <- picp_zero_floor(draw_mean, zero_floor)
      p_mat <- picp_atom_mat(picp_zero_mass_from_draws(dr, floor_m), gt_m, floor_m)
    }
    # Width of the central quantile interval of the draws at each level.
    width_fn <- NULL
    if (isTRUE(width)) {
      tails <- (1 - levels) / 2
      probs <- unique(c(tails, 1 - tails))
      qd <- array(apply(dr, c(2, 3), stats::quantile, probs = probs,
                        names = FALSE, na.rm = TRUE),
                  c(length(probs), dim(dr)[2:3]))
      width_fn <- function(level) {
        t <- (1 - level) / 2
        matrix(qd[match(1 - t, probs), , ] - qd[match(t, probs), , ],
               nrow(gt_m), ncol(gt_m), dimnames = dimnames(gt_m))
      }
    }
    return(list(kind     = "r",
                r_mat    = r_mat,
                p_mat    = p_mat,
                width_fn = width_fn,
                diag     = picp_na_diag(method_name, r_mat, gt_m)))
  }

  if (!is.null(spec$interval_fn))
    return(list(kind = "grid", fn = spec$interval_fn, gt = gt_m,
                mean = spec$mean))

  stop("Method '", method_name, "' needs one of: mean + sd/var, draws, or ",
       "interval_fn.")
}

#' Reshape an r matrix to long format
#'
#' @param r_mat Matrix of `r` values.
#' @param method Method label.
#' @param p_mat Optional matrix of point masses at zero (`NA` = no point mass).
#'
#' @return A data frame with `method`, `cell_type`, `r` and `p`.
#' @md
#' @noRd
#' @keywords internal
picp_mat_to_long <- function(r_mat, method, p_mat = NULL) {
  cn <- colnames(r_mat)
  ct <- if (is.null(cn)) paste0("C", seq_len(ncol(r_mat))) else cn
  data.frame(
    method    = method,
    cell_type = rep(ct, each = nrow(r_mat)),
    r         = as.vector(r_mat),
    p         = if (is.null(p_mat)) NA_real_ else as.vector(p_mat),
    stringsAsFactors = FALSE
  )
}

#' Estimated coverage of r values, with point-mass credit for true zeros
#'
#' @param r Vector of `r` values (smallest level whose interval covers the truth).
#' @param p Vector of point masses at zero (`NA` = scored by `r`).
#' @param levels Desired levels.
#'
#' @return Estimated coverage at each level.
#' @md
#' @noRd
#' @keywords internal
picp_cover_r <- function(r, p, levels) {
  atom <- !is.na(p)
  vapply(levels, function(c) {
    hit <- r <= c
    if (any(atom)) {
      hit <- as.numeric(hit)
      hit[atom] <- picp_atom_credit(p[atom], c)
    }
    mean(hit)
  }, numeric(1))
}

#' Progress bar with elapsed time and ETA for one stage
#'
#' Redraws a single console line, and only when the whole percentage changes,
#' so it can be called on every iteration of a long loop.
#'
#' @param label Stage label printed before the bar.
#' @param total Number of iterations in the stage.
#' @param enabled When `FALSE`, returns `NULL` so callers can skip the call.
#'
#' @return A function of the current iteration, or `NULL`.
#' @md
#' @noRd
#' @keywords internal
picp_progress <- function(label, total, enabled = TRUE) {

  if (!isTRUE(enabled)) return(NULL)

  hms <- function(s) {
    if (!is.finite(s)) return("--:--:--")
    s <- round(s)
    sprintf("%02d:%02d:%02d", s %/% 3600, (s %% 3600) %/% 60, s %% 60)
  }

  start <- Sys.time()
  last  <- -1

  function(i) {
    pct <- floor(100 * i / total)
    if (pct == last && i < total) return(invisible(NULL))
    last <<- pct
    secs <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    eta  <- if (i > 0) secs * (total - i) / i else NA_real_
    cat(sprintf("\r%-24s %s %3d%%  elapsed %s  ETA %s",
                label, quasar_progress_bar(pct), pct, hms(secs), hms(eta)))
    if (i >= total) cat("\n")
    utils::flush.console()
    invisible(NULL)
  }
}

#' Estimated coverage on a grid of desired levels via an interval function
#'
#' @param fn Function of a desired level returning `list(lower, upper)`, and
#'   optionally `zero_mass`, the point mass at zero of each predictive
#'   distribution (samples x cell types).
#' @param gt_m Ground-truth matrix.
#' @param groups Named list mapping curve names to cell-type columns.
#' @param levels Numeric vector of desired levels.
#' @param method Method label.
#' @param na_action One of `"penalize"`, `"drop"`, `"keep"`.
#' @param tick Optional progress callback, called with the level index.
#' @param zero_handling `"point_mass"` or `"hit"`.
#' @param zero_floor Relative zero floor, see \code{\link[=quasar_picp_curve]{quasar_picp_curve()}}.
#' @param mean_m Optional predicted means; the floor is `zero_floor` times the
#'   mean, or 0 without them.
#' @param width Also return the interval-width statistics per group and level.
#' @param width_groups Named list of the groups the widths are summarised
#'   over (default `groups`); the caller passes every cell type plus `All`.
#'
#' @return A data frame with `method`, `cell_type`, `level` and `picp`; with
#'   `width = TRUE` it carries the attribute `width_curve` (`method`,
#'   `cell_type`, `level` and the columns of `picp_width_stat_names`).
#' @md
#' @noRd
#' @keywords internal
picp_grid_curve <- function(fn, gt_m, groups, levels, method,
                             na_action = "penalize", tick = NULL,
                             zero_handling = "point_mass", zero_floor = 0.01,
                             mean_m = NULL, width = FALSE, width_groups = groups) {
  gnames <- names(groups)
  point_mass <- identical(zero_handling, "point_mass")

  mat <- matrix(
    NA_real_,
    length(levels),
    length(gnames),
    dimnames = list(NULL, gnames)
  )
  wstat <- array(NA_real_, c(length(levels), length(width_groups), length(picp_width_stat_names)),
                 dimnames = list(NULL, names(width_groups), picp_width_stat_names))

  inside_list <- vector("list", length(levels))
  bad_list    <- vector("list", length(levels))
  floor_m <- NULL
  p_given <- NULL
  p_grid  <- NULL

  for (i in seq_along(levels)) {
    iv <- fn(levels[i])

    # Bounds and ground truth are paired by sample and cell-type name, as on the
    # mean + sd path. A positional comparison silently scores one cell type
    # against another whenever the two matrices are ordered differently.
    al <- picp_align_pair(iv$lower, gt_m, paste0(method, "$lower"))
    lo <- al$mat
    g  <- al$gt
    up <- picp_align_pair(iv$upper, g, paste0(method, "$upper"))$mat

    inside <- g >= lo & g <= up

    bad_interval <- !is.finite(g) | !is.finite(lo) | !is.finite(up)

    if (na_action == "penalize")
      inside[bad_interval] <- FALSE

    if (na_action == "drop")
      inside[bad_interval] <- NA

    inside_list[[i]] <- inside
    bad_list[[i]]    <- bad_interval

    if (isTRUE(width)) {
      w <- up - lo
      w[!is.finite(w)] <- NA
      for (k in seq_along(width_groups))
        wstat[i, k, ] <- picp_width_stats(w[, width_groups[[k]], drop = FALSE])
    }

    if (point_mass) {
      if (is.null(floor_m)) {
        g_al <- g
        floor_m <- if (is.null(mean_m)) {
          matrix(0, nrow(g), ncol(g), dimnames = dimnames(g))
        } else {
          picp_zero_floor(picp_align_pair(mean_m, g, paste0(method, "$mean"))$mat,
                          zero_floor)
        }
        p_grid <- matrix(0, nrow(g), ncol(g), dimnames = dimnames(g))
      }
      if (is.null(p_given) && !is.null(iv$zero_mass))
        p_given <- picp_align_pair(iv$zero_mass, g, paste0(method, "$zero_mass"))$mat
      # Without a stated point mass it is read off the intervals: a lower bound
      # at or below the floor at level c puts at least (1 - c) / 2 of the mass
      # there, an upper bound at or below the floor at least (1 + c) / 2.
      c_i <- levels[i]
      at_lo <- is.finite(lo) & lo <= floor_m
      at_up <- is.finite(up) & up <= floor_m
      p_grid[at_lo] <- pmax(p_grid[at_lo], (1 - c_i) / 2)
      p_grid[at_up] <- pmax(p_grid[at_up], (1 + c_i) / 2)
    }

    if (!is.null(tick)) tick(i)
  }

  atom <- NULL
  if (point_mass && !is.null(floor_m)) {
    p_use <- if (!is.null(p_given)) p_given else p_grid
    atom  <- picp_atom_mat(p_use, g_al, floor_m)
  }

  for (i in seq_along(levels)) {
    x_all <- inside_list[[i]]
    if (!is.null(atom)) {
      # True zeros get their share of the point mass inside the central band;
      # an invalid interval keeps the na_action outcome.
      use <- !is.na(atom) & !bad_list[[i]]
      if (any(use)) {
        x_all <- x_all * 1
        x_all[use] <- picp_atom_credit(atom[use], levels[i])
      }
    }
    for (k in seq_along(groups)) {
      x <- x_all[, groups[[k]], drop = FALSE]

      mat[i, k] <- if (na_action == "keep" && anyNA(x)) {
        NA_real_
      } else {
        mean(x, na.rm = na_action == "drop")
      }
    }
  }

  out <- do.call(
    rbind,
    lapply(
      gnames,
      function(g)
        data.frame(
          method = method,
          cell_type = g,
          level = levels,
          picp = mat[, g]
        )
    )
  )

  if (isTRUE(width))
    attr(out, "width_curve") <- picp_width_df(wstat, levels, method)

  out
}

# Summary of the per-sample interval widths at each level: the number of intervals, mean, sd, median and the quantiles
# that bound the middle 50% and 90% of the intervals.
picp_width_stat_names <- c("n", "mean", "sd", "median", "q05", "q25", "q75", "q95")

#' Summary of interval widths
#'
#' @param w Matrix or vector of interval widths (`NA` = no interval).
#'
#' @return A named vector with the entries of `picp_width_stat_names`.
#' @md
#' @noRd
#' @keywords internal
picp_width_stats <- function(w) {
  w <- as.vector(w)
  w <- w[is.finite(w)]
  if (!length(w))
    return(stats::setNames(c(0, rep(NA_real_, length(picp_width_stat_names) - 1L)), picp_width_stat_names))
  q <- stats::quantile(w, c(0.5, 0.05, 0.25, 0.75, 0.95), names = FALSE)
  stats::setNames(c(length(w), mean(w), if (length(w) > 1L) stats::sd(w) else NA_real_, q),
                  picp_width_stat_names)
}

#' Width groups: every cell type on its own plus all of them pooled as `All`
#'
#' @param cols Cell-type names.
#'
#' @return A named list mapping group names to cell-type columns.
#' @md
#' @noRd
#' @keywords internal
picp_width_groups <- function(cols) {
  c(stats::setNames(as.list(cols), cols), list(All = cols))
}

#' Long data frame from a levels x groups x statistics width array
#'
#' @param wstat Array `[levels, groups, picp_width_stat_names]`.
#' @param levels Desired levels.
#' @param method Method label.
#'
#' @return A data frame with `method`, `cell_type`, `level` and the width statistics.
#' @md
#' @noRd
#' @keywords internal
picp_width_df <- function(wstat, levels, method) {
  do.call(rbind, lapply(dimnames(wstat)[[2]], function(g)
    data.frame(method = method, cell_type = g, level = levels, wstat[, g, , drop = TRUE],
               row.names = NULL)))
}

#' Interval width statistics per group and level from a width function
#'
#' @param width_fn Function of a level returning a width matrix.
#' @param groups Named list mapping curve names to cell-type columns.
#' @param levels Desired levels.
#' @param method Method label.
#'
#' @return A data frame with `method`, `cell_type`, `level` and the columns of
#'   `picp_width_stat_names`.
#' @md
#' @noRd
#' @keywords internal
picp_width_curve <- function(width_fn, groups, levels, method) {
  wstat <- array(NA_real_, c(length(levels), length(groups), length(picp_width_stat_names)),
                 dimnames = list(NULL, names(groups), picp_width_stat_names))
  for (i in seq_along(levels)) {
    w <- width_fn(levels[i])
    w[!is.finite(w)] <- NA
    for (k in seq_along(groups))
      wstat[i, k, ] <- picp_width_stats(w[, groups[[k]], drop = FALSE])
  }
  picp_width_df(wstat, levels, method)
}

#' Report missing values and the action taken
#'
#' @param diag_df Diagnostics data frame.
#' @param na_action One of `"penalize"`, `"drop"`, `"keep"`.
#' @param quiet Suppress messages.
#'
#' @return `diag_df`, invisibly.
#' @md
#' @noRd
#' @keywords internal
picp_report_na <- function(diag_df, na_action, quiet = FALSE) {
  if (quiet || !nrow(diag_df)) return(invisible(diag_df))
  hit <- diag_df[!is.na(diag_df$affected) & diag_df$affected > 0, , drop = FALSE]
  if (!nrow(hit)) {
    message("Calibration: no missing/non-finite values -- every sample contributes.")
    return(invisible(diag_df))
  }
  what <- switch(
    na_action,
    penalize = paste0(
      "ACTION: affected samples counted as NOT COVERED. ",
      "Denominator stays at the full n."
    ),
    drop = paste0(
      "ACTION: affected samples removed. Denominator SHRINKS to ",
      "n - affected, so coverage is computed on a subset."
    ),
    keep = "ACTION: kept as NA -- affected curves will be NA."
  )
  message("Calibration: missing/non-finite values detected.")
  message("  (a value is affected if gt, mean or sd is NA/NaN/Inf)")
  for (i in seq_len(nrow(hit))) {
    src <- c(if (isTRUE(hit$na_gt[i]   > 0)) paste0("gt ",   hit$na_gt[i]),
             if (isTRUE(hit$na_mean[i] > 0)) paste0("mean ", hit$na_mean[i]),
             if (isTRUE(hit$na_sd[i]   > 0)) paste0("sd ",   hit$na_sd[i]))
    src <- if (length(src)) paste0("  [", paste(src, collapse = ", "), "]") else ""
    message(sprintf("  %-28s %3d of %3d (%5.1f%%)%s",
                    paste0(hit$method[i], " / ", hit$cell_type[i]),
                    hit$affected[i], hit$n[i],
                    100 * hit$affected[i] / hit$n[i], src))
  }
  message("  ", what)
  invisible(diag_df)
}

#' Calibration curve: desired versus estimated coverage
#'
#' Plots, for every desired (nominal) coverage level, the coverage actually
#' estimated from the data. A perfectly calibrated method follows the
#' bisector: a desired 95% interval covers the truth for 95% of samples.
#' Curves below the bisector are over-confident, curves above it are
#' over-conservative.
#'
#' Both QUASAR curves are built the way `quasar()` builds its intervals. With
#' `zero_handling = "hit"`, reading a curve at the fit's `ci` level returns the
#' empirical coverage of the stored `ci_lower`/`ci_upper` and
#' `pi_lower`/`pi_upper`; with the default `"point_mass"` this holds wherever
#' the true proportion is above zero (see *True zeros*):
#' \itemize{
#'   \item CI: the analytic t-interval
#'     `mean +/- qt((1 + c) / 2, M - 1) * sqrt(epistemic_variance)`
#'     (Bootstrapped Deep Ensembles), exact at every level.
#'   \item PI: the central `c` quantile range of the Monte Carlo predictive
#'     draws. When the fit carries `pi_draws` (`quasar_predict(keep_draws =
#'     TRUE)`) those draws are used and the match is exact; otherwise new
#'     draws are generated and the match holds up to Monte Carlo noise.
#' }
#' For a single model, and for methods given as `mean` plus `sd`/`var`, the
#' check is `|gt - mean| <= qnorm((1 + c) / 2) * sd`.
#'
#' Ground truth and intervals are paired by sample and cell-type name, never by
#' position when names are available. An unnamed prediction matrix with the
#' same row count inherits the ground-truth sample order.
#'
#' @section True zeros:
#' An absent cell type has a true proportion of exactly 0, while a predictive
#' distribution for proportions puts a share of its mass at (or practically
#' at) 0. Such a truth is tied with that share and cannot be ranked against it.
#' `zero_handling` decides how it is scored, identically for every method:
#' \describe{
#'   \item{`"point_mass"` (default)}{A truth at or below `zero_floor` times the
#'     method's mean counts as zero. The predictive mass at or below that floor
#'     is a point mass `p` at 0, and the truth's probability integral transform
#'     is spread evenly over `[0, p]` (the randomized PIT used for forecasts
#'     with a point mass at zero, e.g. precipitation). At level `c` the truth
#'     is credited with the share of `[0, p]` inside `[(1 - c) / 2, (1 + c) / 2]`.
#'     A calibrated method then follows the bisector, also on data with many
#'     absent cell types. The point mass is the share of draws at or below the
#'     floor (`draws`, QUASAR's Monte Carlo PI), the normal or t mass below it
#'     (`mean` plus `sd`/`var`, QUASAR's CI; i.e. the distribution censored at
#'     the floor, as clipping the lower bound at 0 does), or, for
#'     `interval_fn`, the `zero_mass` it returns or else the share read off the
#'     intervals at the requested `levels`. For `interval_fn` the floor is
#'     `zero_floor` times its `mean` when given, otherwise 0.}
#'   \item{`"hit"`}{A truth is covered when it lies inside the interval. A
#'     lower bound at 0 covers a true zero at every level at which the point
#'     mass exceeds the lower tail, so curves lie above the bisector on data
#'     with true zeros even for a calibrated method. Matches
#'     direct empirical scoring of the stored intervals when the same draws
#'     and interval construction are used.}
#' }
#' Truths above the floor are scored the same way under both options.
#'
#' @section Missing values:
#' A value is *affected* when the ground truth, the mean or the sd is `NA`,
#' `NaN` or `Inf`. `na_action` decides what happens, and the counts are always
#' reported per method and cell type unless `na_quiet = TRUE`:
#' \describe{
#'   \item{`"penalize"` (default)}{Count affected observations as not covered
#'     at every coverage level. The denominator remains the full `n`.
#'     Thus, failure to provide a valid interval is penalized.}
#'   \item{`"drop"`}{Remove affected samples. The denominator shrinks to
#'     `n - affected`, so coverage refers only to samples for which a valid
#'     interval could be calculated.}
#'   \item{`"keep"`}{Propagate `NA`; affected curves become `NA`.}
#'   \item{`"error"`}{Report the counts, then stop.}
#' }
#'
#' @param quasar A QUASAR result: a list with `cell_proportions` (or `mean`),
#'   `epistemic_variance` (or `var_epistemic`) and `dirichlet_variance` (or
#'   `var_aleatoric`), plus the per-member fields for the Monte Carlo PI.
#' @param gt Ground-truth proportions, samples x cell types. Used for every
#'   method that does not carry its own `gt`.
#' @param methods Optional named list of further methods. Each element supplies
#'   `mean` plus `sd` or `var`; or `draws` (a `[draws, samples, cells]` array,
#'   or set `draws_last = TRUE` for `[samples, cells, draws]`); or
#'   `interval_fn`, a function of a level returning `list(lower, upper)` and
#'   optionally `zero_mass` (point mass at zero, samples x cell types), with an
#'   optional `mean` that sets the zero floor.
#' @param cell_type `"each"` for one facet per cell type, `"all"` to pool all
#'   cell types, `"both"` for both views from one call, or a character vector
#'   of cell types to keep. To pool a subset, pass a `gt` with only those
#'   columns.
#' @param interval Which QUASAR interval(s) to draw: `"pi"` (Monte Carlo draws
#'   including the Dirichlet sampling noise), `"ci"` (analytic t-interval on the
#'   epistemic variance), or both.
#' @param levels Numeric vector of desired coverage levels.
#' @param na_action One of `"penalize"`, `"drop"`, `"keep"`, `"error"`. See
#'   *Missing values*.
#' @param na_quiet Suppress the missing-value report. The counts remain
#'   available via `attr(p, "picp_na")`.
#' @param zero_handling How a true proportion of zero is scored:
#'   `"point_mass"` (default) or `"hit"`. See *True zeros*.
#' @param zero_floor Relative zero floor for `zero_handling = "point_mass"`: a
#'   truth at or below `zero_floor` times the method's mean counts as zero, and
#'   the predictive mass at or below it is the point mass. The default 0.01 is
#'   the floor `quasar()` applies to `pi_lower`.
#' @param width Also return how wide the intervals are (upper minus lower
#'   bound), as data frames next to the coverage plot; no width plot is drawn
#'   and nothing is written to disk. `width_table` holds every `width_step`
#'   from 0 to 1 and `width_curve` every scored level, each with `n`, `mean`,
#'   `sd`, `median`, `q05`, `q25`, `q75` and `q95` of the per-sample widths
#'   for every method and interval, every cell type and pooled (`All`),
#'   whatever `cell_type` selects for the plot. The widths are those of the
#'   intervals the coverage curve scores: QUASAR's Monte Carlo quantile range
#'   with the zero floor, `mean +/- q * sd` clipped to `[0, 1]` (as `quasar()`
#'   clips `ci_lower`/`ci_upper`), the central quantile range of `draws`, or
#'   the bounds of `interval_fn`. Missing widths are left out. At the 100%
#'   level a normal interval covers all of `[0, 1]` (width 1) and draws reach
#'   their full range.
#' @param width_step Step of the width table: levels 0, `width_step`, ...,
#'   1 (default 0.1; 0.05 gives 21 levels). It must divide 1, and every table
#'   level must be part of `levels`.
#' @param colors Optional named vector of colours, one per method.
#' @param quasar_name Legend label for the QUASAR curves.
#' @param linewidth Line width.
#' @param show_bisector Draw the dashed perfect-calibration line.
#' @param title Plot title.
#' @param xlab Label for the x axis (the desired level).
#' @param ylab Label for the y axis (the coverage estimated from the data).
#' @param return_data Return a list instead of the plot object.
#' @param quasar_n_sim Number of predictive draws generated if an eligible
#'   ensemble result does not already contain pi_draws. Default 10000.
#' @param quasar_seed R seed used when generating new predictive draws.
#'   Default 1; ignored when stored draws are reused.
#' @param progress Show a progress bar with elapsed time and ETA for drawing
#'   the QUASAR samples and for scoring each interval across `levels`. On by
#'   default in interactive sessions.
#'
#' @return A `ggplot` object carrying the attributes `picp_curve`,
#'   `picp_metrics`, `picp_na`, `picp_na_action` and `picp_zero_handling`; or,
#'   when `return_data = TRUE`, a list with `plot`, `curve`, `metrics`, `na`,
#'   `na_action` and `zero_handling`. With `width = TRUE`, a list with the
#'   coverage `plot`, `width_table` (every `width_step` from 0 to 1) and
#'   `width_curve` (every level); or, when `return_data = TRUE`, the list above
#'   plus `width_table` and `width_curve`. Both width data frames have
#'   `method`, `cell_type` (every cell type and `All`), `level`, `n`, `mean`,
#'   `sd`, `median`, `q05`, `q25`, `q75` and `q95` of the per-sample widths.
#'   With `cell_type = "both"`, a list with
#'   `each` (per cell type) and `all` (pooled), each holding that return value;
#'   the QUASAR predictive draws are generated once and shared by both.
#'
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
#' calibration <- quasar_picp_curve(
#'   fit, gt = truth, cell_type = "both", interval = c("pi", "ci"),
#'   width = TRUE, return_data = TRUE, progress = FALSE
#' )
#' calibration$each$plot
#' calibration$all$plot
#' calibration$all$metrics
#' calibration$all$width_table
#' }
#' @importFrom ggplot2 aes coord_equal element_blank element_text expansion
#' @importFrom ggplot2 facet_wrap geom_abline geom_line ggplot labs scale_color_manual
#' @importFrom ggplot2 scale_x_continuous scale_y_continuous theme theme_minimal
#' @importFrom rlang .data
#' @md
#' @export
quasar_picp_curve <- function(quasar = NULL,
                              gt = NULL,
                              methods = NULL,
                              cell_type = "each",
                              interval = c("pi", "ci"),
                              levels = seq(0, 1, by = 0.01),
                              na_action = c("penalize", "drop", "keep", "error"),
                              na_quiet = FALSE,
                              zero_handling = c("point_mass", "hit"),
                              zero_floor = 0.01,
                              width = FALSE,
                              width_step = 0.1,
                              colors = NULL,
                              quasar_name = "QUASAR",
                              linewidth = 1,
                              show_bisector = TRUE,
                              title = "Calibration: desired vs estimated coverage",
                              xlab = "Desired coverage",
                              ylab = "Estimated coverage",
                              return_data = FALSE,
                              quasar_n_sim = 10000,
                              quasar_seed = 1,
                              progress = interactive()) {

  interval  <- match.arg(interval, several.ok = TRUE)
  na_action <- match.arg(na_action)
  zero_handling <- match.arg(zero_handling)
  if (!is.numeric(zero_floor) || length(zero_floor) != 1L || !is.finite(zero_floor) ||
      zero_floor < 0)
    stop("`zero_floor` must be a single non-negative number.")
  if (isTRUE(width)) {
    # Table levels 0, width_step, 2 * width_step, ..., 1; each must be one of the scored `levels`.
    n_steps <- if (is.numeric(width_step) && length(width_step) == 1L && is.finite(width_step) &&
                   width_step > 0 && width_step <= 1) 1 / width_step else NA_real_
    if (is.na(n_steps) || abs(n_steps - round(n_steps)) > 1e-9)
      stop("`width_step` must be a single number in (0, 1] that divides 1, e.g. 0.1 or 0.05.")
    width_levels <- seq(0, 1, length.out = round(n_steps) + 1L)
    off_grid <- width_levels[!vapply(width_levels, function(l) any(abs(l - levels) < 1e-9), logical(1))]
    if (length(off_grid))
      stop("`width_step` needs every table level in `levels`; ", length(off_grid), " not found (",
           paste(utils::head(off_grid, 3), collapse = ", "), if (length(off_grid) > 3) ", ..." else "",
           "). Use a `levels` grid that contains them, e.g. seq(0, 1, by = width_step).")
  }
  progress  <- isTRUE(progress)
  if (is.null(cell_type)) cell_type <- "each"

  # Both views from one call: the QUASAR predictive draws are generated once,
  # with the same seed a single call uses, and shared by the per-cell-type and
  # the pooled curve, so each element equals the corresponding single call.
  if (length(cell_type) == 1 && cell_type == "both") {

    if (!is.null(quasar) && "pi" %in% interval) {
      wrapped <- is.list(quasar) && !is.null(quasar$fit)
      fb <- if (wrapped) quasar$fit else quasar
      if (is.null(fb$pi_draws) && picp_has_mc(fb)) {
        if (!progress)
          message("Generating QUASAR predictive draws (n = ", quasar_n_sim, ")")
        set.seed(quasar_seed)
        fb$pi_draws <- quasar_sample_compositions(
          fb$pred_per_member,
          fb$pred_retrain_per_member,
          fb$a0_per_member,
          fb$dirvar_per_member,
          n_sim = quasar_n_sim,
          aleatoric = TRUE,
          on_progress = picp_progress(paste0(quasar_name, " draws"), quasar_n_sim, progress)
        )
        if (wrapped) quasar$fit <- fb else quasar <- fb
      }
    }

    run <- function(view) quasar_picp_curve(
      quasar = quasar, gt = gt, methods = methods, cell_type = view,
      interval = interval, levels = levels, na_action = na_action,
      na_quiet = na_quiet, zero_handling = zero_handling, zero_floor = zero_floor,
      width = width, width_step = width_step, colors = colors,
      quasar_name = quasar_name, linewidth = linewidth,
      show_bisector = show_bisector, title = title, xlab = xlab, ylab = ylab,
      return_data = return_data, quasar_n_sim = quasar_n_sim,
      quasar_seed = quasar_seed, progress = progress)

    return(list(each = run("each"), all = run("all")))
  }

  shared_gt <- picp_as_gt(gt, "gt")

  # The fit carries the proportions it was scored against, so an omitted `gt`
  # falls back to those rather than failing.
  if (is.null(shared_gt) && !is.null(quasar)) {

    f0 <- if (is.list(quasar) && !is.null(quasar$fit)) quasar$fit else quasar

    shared_gt <- picp_as_gt(
      qz_get(f0, c("gt_prop", "ground_truth_proportions")),
      "quasar$gt_prop"
    )
  }

  specs <- list()

  # if (!is.null(quasar)) {
  #   mean_m <- qz_get(quasar, c("cell_proportions", "mean"))
  #   if (is.null(mean_m)) stop("`quasar` has no cell_proportions / mean.")
  #   v_epi <- qz_get(quasar, c("model_variance", "var_epistemic"))
  #   v_ale <- qz_get(quasar, c("dirichlet_variance", "var_aleatoric"))

  #   for (iv in interval) {
  #     if (iv == "pi") {
  #       if (is.null(v_epi) || is.null(v_ale))
  #         stop("PI curve needs model_variance and dirichlet_variance.")
  #       v <- as.matrix(v_epi) + as.matrix(v_ale)
  #     } else {
  #       if (is.null(v_epi)) stop("CI curve needs model_variance.")
  #       v <- as.matrix(v_epi)
  #     }
  #     lab <- if (length(interval) > 1) paste0(quasar_name, " (", toupper(iv), ")")
  #            else quasar_name
  #     specs[[lab]] <- list(mean = mean_m, var = v)
  #   }
  # }

  if (!is.null(quasar)) {

    f <- if (is.list(quasar) && !is.null(quasar$fit)) quasar$fit else quasar

    mean_m <- qz_get(f, c("cell_proportions", "mean"))
    if (is.null(mean_m)) stop("`quasar` has no cell_proportions / mean.")
    mean_m <- as.matrix(mean_m)

    # Epistemic variance sigma^2_classical + sigma^2_optim / M, the variance
    # quasar() builds ci_lower / ci_upper from. model_variance is sigma^2_optim
    # alone and is only a fallback for hand-built inputs.
    v_epi <- qz_get(f, c("epistemic_variance", "var_epistemic", "model_variance"))
    v_ale <- qz_get(f, c("dirichlet_variance", "var_aleatoric"))

    n_members <- if (!is.null(f$pred_per_member)) length(f$pred_per_member) else 1L

    has_mc <- picp_has_mc(f)

    # Central quantile intervals of the draws, computed with the same
    # stats::quantile call quasar() uses for pi_lower / pi_upper. All levels are
    # evaluated in one pass per sample and cell type instead of once per level.
    make_interval_fn <- function(draws, reference_mean) {

      tails <- (1 - levels) / 2
      probs <- unique(c(tails, 1 - tails))
      dims  <- c(length(probs), dim(draws)[2:3])

      q <- array(apply(draws, c(2, 3), stats::quantile, probs = probs,
                       names = FALSE, na.rm = TRUE), dims)

      if (!all(dims[2:3] == dim(reference_mean)))
        stop("QUASAR draw quantiles do not match the dimensions of cell_proportions.")

      # Point mass at zero for zero_handling = "point_mass": the share of draws
      # at or below the zero floor, taken from the draws themselves.
      zero_mass <- if (zero_handling == "point_mass") {
        fl <- picp_zero_floor(reference_mean, zero_floor)
        picp_zero_mass_from_draws(draws, fl)
      } else NULL
      if (!is.null(zero_mass)) dimnames(zero_mass) <- dimnames(reference_mean)

      function(level) {
        tail_prob <- (1 - level) / 2
        lower <- q[match(tail_prob,     probs), , , drop = TRUE]
        upper <- q[match(1 - tail_prob, probs), , , drop = TRUE]
        lower <- matrix(lower, nrow(reference_mean), ncol(reference_mean),
                        dimnames = dimnames(reference_mean))
        upper <- matrix(upper, nrow(reference_mean), ncol(reference_mean),
                        dimnames = dimnames(reference_mean))
        # Same relative zero floor quasar() applies to pi_lower, so the curve
        # scores the intervals quasar() reports.
        lower <- quasar_relative_zero_floor(lower, reference_mean)
        list(lower = lower, upper = upper, zero_mass = zero_mass)
      }
    }

    for (iv in interval) {

      lab <- if (length(interval) > 1) paste0(quasar_name, " (", toupper(iv), ")")
             else quasar_name

      if (iv == "ci") {

        # Analytic t-interval mean +/- qt((1 + c) / 2, M - 1) * sqrt(epistemic),
        # the interval quasar() reports as ci_lower / ci_upper. A single model
        # has zero epistemic variance, i.e. the zero-width interval quasar()
        # reports in that case.
        if (is.null(v_epi))
          stop("A CI curve needs epistemic_variance / var_epistemic.")

        specs[[lab]] <- list(mean = mean_m,
                             var  = as.matrix(v_epi),
                             df   = if (n_members > 1L) n_members - 1L else Inf)
        next
      }

      if (has_mc) {

        # Draws stored by quasar_predict(keep_draws = TRUE) are the ones
        # pi_lower / pi_upper were taken from, so they reproduce the fit's
        # prediction interval exactly. Without them, fresh draws are generated
        # the same way, which matches only up to Monte Carlo noise.
        pi_draws <- f$pi_draws

        if (is.null(pi_draws)) {

          if (!progress)
            message("Generating QUASAR predictive draws (n = ", quasar_n_sim, ")")

          set.seed(quasar_seed)

          pi_draws <- quasar_sample_compositions(
            f$pred_per_member,
            f$pred_retrain_per_member,
            f$a0_per_member,
            f$dirvar_per_member,
            n_sim = quasar_n_sim,
            aleatoric = TRUE,
            on_progress = picp_progress(paste0(lab, " draws"), quasar_n_sim, progress)
          )
        }

        specs[[lab]] <- list(interval_fn = make_interval_fn(pi_draws, mean_m),
                             mean = mean_m)

      } else {

        if (is.null(v_epi) || is.null(v_ale))
          stop("A PI curve needs either the per-member fields for Monte Carlo ",
               "draws, or epistemic_variance and dirichlet_variance for the ",
               "Gaussian form.")

        message("Single model: using a Gaussian predictive interval from ",
                "epistemic_variance + dirichlet_variance.")

        specs[[lab]] <- list(mean = mean_m,
                             var  = as.matrix(v_epi) + as.matrix(v_ale))
      }
    }
  }

  if (!is.null(methods)) {
    if (is.null(names(methods)) || any(names(methods) == ""))
      stop("`methods` must be a named list.")
    for (nm in names(methods)) specs[[nm]] <- methods[[nm]]
  }

  if (!length(specs))
    stop("Nothing to plot: supply `quasar` and/or `methods`.")

  width <- isTRUE(width)

  r_specs    <- list()
  p_specs    <- list()
  w_specs    <- list()
  grid_specs <- list()
  diag_parts <- list()
  avail_ct   <- character(0)

  for (nm in names(specs)) {
    built <- picp_build(specs[[nm]], shared_gt, nm,
                        zero_handling = zero_handling, zero_floor = zero_floor,
                        width = width, levels = levels)
    if (built$kind == "r") {
      r_specs[[nm]] <- built$r_mat
      p_specs[[nm]] <- built$p_mat
      w_specs[nm]   <- list(built$width_fn)
      diag_parts[[length(diag_parts) + 1L]] <- built$diag
      avail_ct <- union(avail_ct, colnames(built$r_mat))
    } else {
      grid_specs[[nm]] <- built
      diag_parts[[length(diag_parts) + 1L]] <- picp_grid_diag(nm, built$gt)
      avail_ct <- union(avail_ct, colnames(built$gt))
    }
  }

  na_report  <- do.call(rbind, diag_parts)
  n_affected <- sum(na_report$affected, na.rm = TRUE)
  if (na_action == "error" && n_affected > 0) {
    picp_report_na(na_report, "drop", quiet = FALSE)
    stop("na_action = 'error': ", n_affected, " non-finite value(s) found.")
  }
  picp_report_na(na_report, na_action, quiet = na_quiet)

  if (na_action == "penalize")
    r_specs <- lapply(r_specs, function(m) { m[!is.finite(m)] <- Inf; m })

  if (length(cell_type) == 1 && cell_type == "all") {
    aggregate <- TRUE;  target <- NULL
  } else if (length(cell_type) == 1 && cell_type == "each") {
    aggregate <- FALSE; target <- avail_ct
  } else {
    aggregate <- FALSE; target <- cell_type
    miss <- setdiff(target, avail_ct)
    if (length(miss))
      stop("Unknown cell type(s): ", paste(miss, collapse = ", "),
           ". Available: ", paste(avail_ct, collapse = ", "))
  }

  curve_parts <- list()

  if (length(r_specs)) {
    rall <- do.call(rbind, lapply(names(r_specs), function(nm) {
      rdf <- picp_mat_to_long(r_specs[[nm]], nm, p_specs[[nm]])
      if (na_action == "drop") rdf <- rdf[is.finite(rdf$r), , drop = FALSE]
      rdf
    }))
    if (aggregate) {
      for (g in split(rall, rall$method))
        curve_parts[[length(curve_parts) + 1L]] <-
          data.frame(method = g$method[1], cell_type = "All",
                     level = levels, picp = picp_cover_r(g$r, g$p, levels))
    } else {
      sub <- rall[rall$cell_type %in% target, , drop = FALSE]
      for (g in split(sub, list(sub$method, sub$cell_type), drop = TRUE))
        curve_parts[[length(curve_parts) + 1L]] <-
          data.frame(method = g$method[1], cell_type = g$cell_type[1],
                     level = levels, picp = picp_cover_r(g$r, g$p, levels))
    }
  }

  grid_widths <- list()
  for (nm in names(grid_specs)) {
    gs <- grid_specs[[nm]]
    if (aggregate) {
      groups <- list(All = colnames(gs$gt))
    } else {
      present <- intersect(target, colnames(gs$gt))
      groups  <- setNames(as.list(present), present)
    }
    if (length(groups)) {
      part <- picp_grid_curve(gs$fn, gs$gt, groups, levels, nm, na_action,
                              tick = picp_progress(paste0(nm, " coverage"),
                                                   length(levels), progress),
                              zero_handling = zero_handling, zero_floor = zero_floor,
                              mean_m = gs$mean, width = width,
                              width_groups = picp_width_groups(colnames(gs$gt)))
      curve_parts[[length(curve_parts) + 1L]] <- part
      grid_widths[[nm]] <- attr(part, "width_curve")
    }
  }

  curve_df <- do.call(rbind, curve_parts)

  # Widths of the intervals that were scored, per method, level, every cell type and pooled ("All"), whatever `cell_type`
  # selects for the plots, so the table always carries both.
  width_all <- NULL
  width_tab <- NULL
  meth_order <- unique(c(grep(quasar_name, names(specs), value = TRUE), names(specs)))
  if (width) {
    width_parts <- list()
    for (nm in names(w_specs)) {
      wf <- w_specs[[nm]]
      if (is.null(wf)) next
      width_parts[[length(width_parts) + 1L]] <-
        picp_width_curve(wf, picp_width_groups(colnames(r_specs[[nm]])), levels, nm)
    }
    width_all <- do.call(rbind, c(width_parts, unname(grid_widths)))
    rownames(width_all) <- NULL
    # Table: every width_step from 0 to 1, levels snapped to the step grid.
    keep_lv <- vapply(width_all$level, function(l) any(abs(l - width_levels) < 1e-9), logical(1))
    width_tab <- width_all[keep_lv, , drop = FALSE]
    width_tab$level <- width_levels[vapply(width_tab$level, function(l) which.min(abs(l - width_levels)), integer(1))]
    width_tab <- width_tab[order(width_tab$method, width_tab$cell_type, width_tab$level), , drop = FALSE]
    rownames(width_tab) <- NULL
    width_tab$method <- factor(width_tab$method, levels = intersect(meth_order, unique(width_tab$method)))
    width_all$method <- factor(width_all$method, levels = intersect(meth_order, unique(width_all$method)))
  }

  meth_levels <- unique(c(grep(quasar_name, names(specs), value = TRUE),
                          names(specs)))
  meth_levels <- meth_levels[meth_levels %in% unique(curve_df$method)]
  curve_df$method <- factor(curve_df$method, levels = meth_levels)

  metric_key <- if (aggregate) "method" else c("method", "cell_type")
  metrics <- do.call(rbind, lapply(
    split(curve_df, curve_df[metric_key], drop = TRUE),
    function(d) {
      err  <- abs(d$picp - d$level)
      area <- sum(diff(d$level) *
                  (utils::head(err, -1) + utils::tail(err, -1)) / 2)
      data.frame(d[1, metric_key, drop = FALSE],
                 MACE = mean(err), miscal_area = area, row.names = NULL)
    }))
  metrics <- metrics[order(metrics$MACE), , drop = FALSE]

  if (!aggregate && n_affected > 0) {
    key <- paste(na_report$method, na_report$cell_type)
    metrics$n_affected <- na_report$affected[
      match(paste(metrics$method, metrics$cell_type), key)]
  }

  message("Calibration error (lower = better):")
  for (i in seq_len(nrow(metrics))) {
    tag <- if (aggregate) as.character(metrics$method[i])
           else paste0(metrics$method[i], " / ", metrics$cell_type[i])
    flag <- if (!is.null(metrics$n_affected) &&
                !is.na(metrics$n_affected[i]) &&
                metrics$n_affected[i] > 0) {
      sprintf(
        "   (* %d %s)",
        metrics$n_affected[i],
        switch(
          na_action,
          penalize = "penalized",
          drop = "dropped",
          keep = "kept as NA",
          error = "affected"
        )
      )
    } else ""
    message(sprintf("  %-28s MACE = %.4f   area = %.4f%s",
                    tag, metrics$MACE[i], metrics$miscal_area[i], flag))
  }

  if (is.null(colors)) {
    base <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
              "#56B4E9", "#D55E00", "#F0E442", "#999999", "#332288")
    n <- length(meth_levels)
    pal <- if (n <= length(base)) base[seq_len(n)]
           else c(base, grDevices::hcl.colors(n - length(base), "Dark 3"))
    if (n > length(base))
      warning("More methods (", n, ") than curated colors (", length(base),
              "); extra colors generated and may be less distinct.")
    colors <- setNames(pal, meth_levels)
  }

  single_ct <- !aggregate && length(unique(curve_df$cell_type)) == 1
  do_facet  <- !aggregate && !single_ct
  plot_title <- if (single_ct) paste0(title, " \u2014 ", unique(curve_df$cell_type))
                else title

  sub_txt <- "dashed = perfect calibration"
  if (zero_handling == "point_mass")
    sub_txt <- paste0(sub_txt, "  \u00b7  true zeros scored as a point mass")

  if (n_affected > 0) {
    sub_txt <- paste0(
      sub_txt, "  \u00b7  ", n_affected,
      switch(
        na_action,
        penalize = " missing value(s) counted as not covered",
        drop = " missing value(s) dropped",
        keep = " missing value(s) kept as NA",
        error = " missing value(s)"
      )
    )
  }

  p <- ggplot(curve_df, aes(.data$level, .data$picp, color = .data$method))
  if (show_bisector)
    p <- p + geom_abline(slope = 1, intercept = 0,
                         linetype = "dashed", color = "grey35", linewidth = 0.6)
  p <- p +
    geom_line(linewidth = linewidth) +
    scale_color_manual(values = colors, drop = FALSE) +
    scale_x_continuous(limits = c(0, 1),breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.01))) +
    scale_y_continuous(limits = c(0, 1),breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.01))) +
    coord_equal() +
    theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = xlab, y = ylab, color = NULL,
         title = plot_title, subtitle = sub_txt) +
    theme(legend.position = "top",
          panel.grid.minor = element_blank(),
          plot.subtitle = element_text(size = 10, color = "grey40"),panel.spacing.x = grid::unit(0.6, "cm"))

  if (do_facet) p <- p + facet_wrap(~ cell_type)

  attr(p, "picp_curve")     <- curve_df
  attr(p, "picp_metrics")   <- metrics
  attr(p, "picp_na")        <- na_report
  attr(p, "picp_na_action") <- na_action
  attr(p, "picp_zero_handling") <- zero_handling

  # The widths come back as data frames next to the coverage plot; no width plot is drawn.
  if (return_data) {
    out <- list(plot = p, curve = curve_df, metrics = metrics, na = na_report,
                na_action = na_action, zero_handling = zero_handling)
    if (width) {
      out$width_table <- width_tab
      out$width_curve <- width_all
    }
    out
  } else if (width) {
    list(plot = p, width_table = width_tab, width_curve = width_all)
  } else p
}
