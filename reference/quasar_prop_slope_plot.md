# Plot cell-type proportions by condition

Draws boxplots with connected condition means and medians, grouped by a
metadata facet. The connecting lines summarize groups, not paired
individuals. Optionally annotates an unpaired significance test in each
panel.

## Usage

``` r
quasar_prop_slope_plot(
  proportions,
  meta,
  celltypes = NULL,
  condition_levels = NULL,
  facet_levels = NULL,
  stats = FALSE,
  test = c("wilcox", "t.test"),
  p_adjust = "none",
  colors = NULL,
  free_y = TRUE,
  facet_nrow = 1,
  point_size = 3,
  box_width = 0.55,
  star_size = 5,
  title = NULL
)
```

## Arguments

- proportions:

  Numeric matrix or data frame with sample row names and cell-type
  column names.

- meta:

  Data frame with at least three columns, interpreted by position:
  sample ID, condition (x axis), and facet. Sample IDs are matched to
  rownames(proportions); unmatched metadata rows are dropped with a
  warning.

- celltypes:

  Cell types to plot; NULL uses all columns of proportions.

- condition_levels, facet_levels:

  Optional explicit level order. Otherwise, numeric labels or numeric
  portions of labels are ordered numerically when possible, with
  alphabetical ordering as the fallback.

- stats:

  Annotate per-panel significance tests; default FALSE.

- test:

  "wilcox" uses an unpaired Wilcoxon test for two conditions and a
  Kruskal-Wallis test for more than two. "t.test" uses an unpaired t
  test or one-way ANOVA, respectively. Failed tests are omitted.

- p_adjust:

  Multiple-testing adjustment passed to stats::p.adjust across
  successfully tested panels; default "none".

- colors:

  Named fill colors indexed by condition.

- free_y:

  Allow different y scales across cell-type rows when plotting multiple
  cell types. Default TRUE.

- facet_nrow:

  Number of facet rows when plotting a single cell type.

- point_size:

  Size of the mean and median markers.

- box_width:

  Width of each boxplot.

- star_size:

  Size of significance labels.

- title:

  Optional plot title; NULL generates a title from the inputs.

## Value

A ggplot object. Missing proportions are omitted. Significance labels
are ns, \*, \*\*, \*\*\*, and \*\*\*\* for adjusted p-values above 0.05,
at most 0.05, at most 0.01, at most 0.001, and at most 0.0001,
respectively.

## Example data

The examples use
[QuasarDeconData](https://github.com/SergejRuff/QuasarDeconData).
Install it with `pak::pak("SergejRuff/QuasarDeconData")`. Data loading
and model fitting are not run automatically.

## Examples

``` r
if (FALSE) { # \dontrun{
# Install once if needed:
# pak::pak("SergejRuff/QuasarDeconData")
library(quasar)
library(QuasarDeconData)
pbulk <- load_cov_pbulk(1)
truth <- pbulk$ground_truth_proportions
# Illustrative grouping only: replace with actual sample-level metadata.
# Single-cell donor metadata cannot be matched directly to pseudobulk samples.
meta <- data.frame(
  sample_id = rownames(truth),
  condition = rep(c("group_1", "group_2"), length.out = nrow(truth)),
  cohort = "COVID-19 pseudobulks"
)
quasar_prop_slope_plot(truth, meta, celltypes = colnames(truth)[1],
                       stats = FALSE, title = "Known pseudobulk proportions")
} # }
```
