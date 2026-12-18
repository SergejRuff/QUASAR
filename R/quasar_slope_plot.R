#' Plot cell-type proportions by condition
#'
#' Draws boxplots with connected condition means and medians, grouped by a
#' metadata facet. The connecting lines summarize groups, not paired individuals.
#' Optionally annotates an unpaired significance test in each panel.
#'
#' @param proportions Numeric matrix or data frame with sample row names and
#'   cell-type column names.
#' @param meta Data frame with at least three columns, interpreted by position:
#'   sample ID, condition (x axis), and facet. Sample IDs are matched to
#'   rownames(proportions); unmatched metadata rows are dropped with a warning.
#' @param celltypes Cell types to plot; NULL uses all columns of proportions.
#' @param condition_levels,facet_levels Optional explicit level order. Otherwise,
#'   numeric labels or numeric portions of labels are ordered numerically when
#'   possible, with alphabetical ordering as the fallback.
#' @param stats Annotate per-panel significance tests; default FALSE.
#' @param test "wilcox" uses an unpaired Wilcoxon test for two conditions and a
#'   Kruskal-Wallis test for more than two. "t.test" uses an unpaired t test or
#'   one-way ANOVA, respectively. Failed tests are omitted.
#' @param p_adjust Multiple-testing adjustment passed to stats::p.adjust across
#'   successfully tested panels; default "none".
#' @param colors Named fill colors indexed by condition.
#' @param free_y Allow different y scales across cell-type rows when plotting
#'   multiple cell types. Default TRUE.
#' @param facet_nrow Number of facet rows when plotting a single cell type.
#' @param point_size Size of the mean and median markers.
#' @param box_width Width of each boxplot.
#' @param star_size Size of significance labels.
#' @param title Optional plot title; NULL generates a title from the inputs.
#'
#' @return A ggplot object. Missing proportions are omitted. Significance labels
#'   are ns, *, **, ***, and **** for adjusted p-values above 0.05, at most 0.05,
#'   at most 0.01, at most 0.001, and at most 0.0001, respectively.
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
#' pbulk <- load_cov_pbulk(1)
#' truth <- pbulk$ground_truth_proportions
#' # Illustrative grouping only: replace with actual sample-level metadata.
#' # Single-cell donor metadata cannot be matched directly to pseudobulk samples.
#' meta <- data.frame(
#'   sample_id = rownames(truth),
#'   condition = rep(c("group_1", "group_2"), length.out = nrow(truth)),
#'   cohort = "COVID-19 pseudobulks"
#' )
#' quasar_prop_slope_plot(truth, meta, celltypes = colnames(truth)[1],
#'                        stats = FALSE, title = "Known pseudobulk proportions")
#' }
#' @importFrom ggplot2 aes element_blank expansion facet_grid facet_wrap
#' @importFrom ggplot2 geom_boxplot geom_line geom_point geom_segment geom_text ggplot labs
#' @importFrom ggplot2 scale_colour_manual scale_fill_manual scale_linetype_manual
#' @importFrom ggplot2 scale_shape_manual scale_y_continuous theme theme_bw
#' @importFrom rlang .data
#' @importFrom scales hue_pal
#' @importFrom stats aggregate aov kruskal.test p.adjust t.test wilcox.test
#' @md
#' @export
quasar_prop_slope_plot <- function(proportions, meta,
                                   celltypes = NULL,
                                   condition_levels = NULL, facet_levels = NULL,
                                   stats = FALSE, test = c("wilcox", "t.test"),
                                   p_adjust = "none",
                                   colors = NULL, free_y = TRUE, facet_nrow = 1,
                                   point_size = 3, box_width = 0.55, star_size = 5,
                                   title = NULL) {

  test <- match.arg(test)
  proportions <- as.matrix(proportions)
  meta <- as.data.frame(meta)

  sample_col    <- names(meta)[1]
  condition_col <- names(meta)[2]
  facet_col     <- names(meta)[3]

  if (is.null(celltypes)) celltypes <- colnames(proportions)
  miss <- setdiff(celltypes, colnames(proportions))
  if (length(miss)) stop("Cell type(s) not in proportions: ", paste(miss, collapse = ", "))

  idx <- match(as.character(meta[[sample_col]]), rownames(proportions))
  if (anyNA(idx)) {
    warning(sum(is.na(idx)), " meta sample(s) not found in proportions; dropped.")
    meta <- meta[!is.na(idx), , drop = FALSE]; idx <- idx[!is.na(idx)]
  }
  P <- proportions[idx, celltypes, drop = FALSE]
  n <- nrow(meta); k <- length(celltypes)

  long <- data.frame(
    condition = rep(as.character(meta[[condition_col]]), times = k),
    facet     = rep(as.character(meta[[facet_col]]),     times = k),
    celltype  = rep(celltypes, each = n),
    prop      = as.vector(P),
    stringsAsFactors = FALSE
  )
  long <- long[!is.na(long$prop), , drop = FALSE]

  order_factor <- function(v, lvls = NULL) {
    if (!is.null(lvls)) return(factor(v, levels = lvls))
    u <- unique(v); num <- suppressWarnings(as.numeric(u))
    if (!anyNA(num))  return(factor(v, levels = u[order(num)]))
    lead <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*", "\\1", u)))
    if (!anyNA(lead)) return(factor(v, levels = u[order(lead)]))
    factor(v, levels = sort(u))
  }
  long$condition <- order_factor(long$condition, condition_levels)
  long$facet     <- order_factor(long$facet, facet_levels)
  long$celltype  <- factor(long$celltype, levels = celltypes)
  cl <- levels(long$condition); n_cond <- length(cl)

  # mean + median per panel/condition, reshaped long for two point/line series
  m_mean <- aggregate(prop ~ celltype + facet + condition, long, mean)
  m_med  <- aggregate(prop ~ celltype + facet + condition, long, median)
  summ_long <- rbind(
    data.frame(m_mean[c("celltype","facet","condition")], stat = "mean",   value = m_mean$prop),
    data.frame(m_med [c("celltype","facet","condition")], stat = "median", value = m_med$prop)
  )
  summ_long$stat <- factor(summ_long$stat, levels = c("mean", "median"))

  # condition fill colours
  if (is.null(colors))
    colors <- if (n_cond == 2) setNames(c("#4393C3", "#D6604D"), cl)
              else setNames(scales::hue_pal()(n_cond), cl)

  stat_cols   <- c(mean = "#1B7837", median = "#762A83")
  stat_shapes <- c(mean = 16,        median = 17)
  stat_lty    <- c(mean = "solid",   median = "dashed")

  single <- k == 1
  if (is.null(title))
    title <- if (single) paste0(celltypes, ": ", paste(cl, collapse = " vs "))
             else "Cell-type proportions"

  p <- ggplot(long, aes(.data$condition, .data$prop)) +
    geom_boxplot(aes(fill = .data$condition), width = box_width, alpha = 0.35,
                 colour = "grey40", outlier.size = 0.6) +
    geom_line(data = summ_long,
              aes(.data$condition, .data$value, group = .data$stat,
                  colour = .data$stat, linetype = .data$stat),
              linewidth = 0.7) +
    geom_point(data = summ_long,
               aes(.data$condition, .data$value, colour = .data$stat,
                   shape = .data$stat), size = point_size) +
    scale_fill_manual(values = colors, name = "Condition") +
    scale_colour_manual(values = stat_cols,   name = "Summary") +
    scale_shape_manual(values  = stat_shapes, name = "Summary") +
    scale_linetype_manual(values = stat_lty,  name = "Summary") +
    labs(title = title, x = NULL, y = "Estimated proportion") +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = "top")

  # optional significance stars
  if (stats && n_cond >= 2) {
    parts <- split(long, interaction(long$celltype, long$facet, drop = TRUE))
    st <- do.call(rbind, lapply(parts, function(d) {
      if (length(unique(d$condition)) < 2) return(NULL)
      pval <- tryCatch({
        if (n_cond == 2)
          if (test == "wilcox") suppressWarnings(wilcox.test(prop ~ condition, d)$p.value)
          else                  t.test(prop ~ condition, d)$p.value
        else
          if (test == "wilcox") kruskal.test(prop ~ condition, d)$p.value
          else                  summary(aov(prop ~ condition, d))[[1]][["Pr(>F)"]][1]
      }, error = function(e) NA_real_)
      if (is.na(pval)) return(NULL)
      data.frame(celltype = d$celltype[1], facet = d$facet[1], p = pval)
    }))
    if (!is.null(st) && nrow(st)) {
      st$p.adj <- p.adjust(st$p, method = p_adjust)
      st$stars <- as.character(cut(st$p.adj,
                    breaks = c(-Inf, 1e-4, 1e-3, 1e-2, 5e-2, Inf),
                    labels = c("****", "***", "**", "*", "ns")))
      ymax <- aggregate(prop ~ celltype + facet, long, max)
      st <- merge(st, ymax, by = c("celltype", "facet"))
      st$celltype <- factor(st$celltype, levels = celltypes)
      st$facet    <- factor(st$facet,    levels = levels(long$facet))
      st$y.b <- st$prop * 1.05; st$y.t <- st$prop * 1.12
      st$xmid <- (1 + n_cond) / 2

      if (n_cond == 2)
        p <- p + geom_segment(data = st, inherit.aes = FALSE,
                              aes(x = 1, xend = 2, y = .data$y.b, yend = .data$y.b),
                              colour = "grey30", linewidth = 0.4)
      p <- p + geom_text(data = st, inherit.aes = FALSE,
                         aes(x = .data$xmid, y = .data$y.t, label = .data$stars),
                         size = star_size, vjust = 0)
    }
    p <- p + scale_y_continuous(expand = expansion(mult = c(0.05, 0.18)))
  }

  if (single) p + facet_wrap(~ facet, nrow = facet_nrow)
  else        p + facet_grid(celltype ~ facet, scales = if (free_y) "free_y" else "fixed")
}