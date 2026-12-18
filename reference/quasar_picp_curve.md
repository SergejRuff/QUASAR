# Calibration curve: desired versus estimated coverage

Plots, for every desired (nominal) coverage level, the coverage actually
estimated from the data. A perfectly calibrated method follows the
bisector: a desired 95% interval covers the truth for 95% of samples.
Curves below the bisector are over-confident, curves above it are
over-conservative.

## Usage

``` r
quasar_picp_curve(
  quasar = NULL,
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
  progress = interactive()
)
```

## Arguments

- quasar:

  A QUASAR result: a list with `cell_proportions` (or `mean`),
  `epistemic_variance` (or `var_epistemic`) and `dirichlet_variance` (or
  `var_aleatoric`), plus the per-member fields for the Monte Carlo PI.

- gt:

  Ground-truth proportions, samples x cell types. Used for every method
  that does not carry its own `gt`.

- methods:

  Optional named list of further methods. Each element supplies `mean`
  plus `sd` or `var`; or `draws` (a `[draws, samples, cells]` array, or
  set `draws_last = TRUE` for `[samples, cells, draws]`); or
  `interval_fn`, a function of a level returning `list(lower, upper)`
  and optionally `zero_mass` (point mass at zero, samples x cell types),
  with an optional `mean` that sets the zero floor.

- cell_type:

  `"each"` for one facet per cell type, `"all"` to pool all cell types,
  `"both"` for both views from one call, or a character vector of cell
  types to keep. To pool a subset, pass a `gt` with only those columns.

- interval:

  Which QUASAR interval(s) to draw: `"pi"` (Monte Carlo draws including
  the Dirichlet sampling noise), `"ci"` (analytic t-interval on the
  epistemic variance), or both.

- levels:

  Numeric vector of desired coverage levels.

- na_action:

  One of `"penalize"`, `"drop"`, `"keep"`, `"error"`. See *Missing
  values*.

- na_quiet:

  Suppress the missing-value report. The counts remain available via
  `attr(p, "picp_na")`.

- zero_handling:

  How a true proportion of zero is scored: `"point_mass"` (default) or
  `"hit"`. See *True zeros*.

- zero_floor:

  Relative zero floor for `zero_handling = "point_mass"`: a truth at or
  below `zero_floor` times the method's mean counts as zero, and the
  predictive mass at or below it is the point mass. The default 0.01 is
  the floor
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md)
  applies to `pi_lower`.

- width:

  Also return how wide the intervals are (upper minus lower bound), as
  data frames next to the coverage plot; no width plot is drawn and
  nothing is written to disk. `width_table` holds every `width_step`
  from 0 to 1 and `width_curve` every scored level, each with `n`,
  `mean`, `sd`, `median`, `q05`, `q25`, `q75` and `q95` of the
  per-sample widths for every method and interval, every cell type and
  pooled (`All`), whatever `cell_type` selects for the plot. The widths
  are those of the intervals the coverage curve scores: QUASAR's Monte
  Carlo quantile range with the zero floor, `mean +/- q * sd` clipped to
  `[0, 1]` (as
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md)
  clips `ci_lower`/`ci_upper`), the central quantile range of `draws`,
  or the bounds of `interval_fn`. Missing widths are left out. At the
  100% level a normal interval covers all of `[0, 1]` (width 1) and
  draws reach their full range.

- width_step:

  Step of the width table: levels 0, `width_step`, ..., 1 (default 0.1;
  0.05 gives 21 levels). It must divide 1, and every table level must be
  part of `levels`.

- colors:

  Optional named vector of colours, one per method.

- quasar_name:

  Legend label for the QUASAR curves.

- linewidth:

  Line width.

- show_bisector:

  Draw the dashed perfect-calibration line.

- title:

  Plot title.

- xlab:

  Label for the x axis (the desired level).

- ylab:

  Label for the y axis (the coverage estimated from the data).

- return_data:

  Return a list instead of the plot object.

- quasar_n_sim:

  Number of predictive draws generated if an eligible ensemble result
  does not already contain pi_draws. Default 10000.

- quasar_seed:

  R seed used when generating new predictive draws. Default 1; ignored
  when stored draws are reused.

- progress:

  Show a progress bar with elapsed time and ETA for drawing the QUASAR
  samples and for scoring each interval across `levels`. On by default
  in interactive sessions.

## Value

A `ggplot` object carrying the attributes `picp_curve`, `picp_metrics`,
`picp_na`, `picp_na_action` and `picp_zero_handling`; or, when
`return_data = TRUE`, a list with `plot`, `curve`, `metrics`, `na`,
`na_action` and `zero_handling`. With `width = TRUE`, a list with the
coverage `plot`, `width_table` (every `width_step` from 0 to 1) and
`width_curve` (every level); or, when `return_data = TRUE`, the list
above plus `width_table` and `width_curve`. Both width data frames have
`method`, `cell_type` (every cell type and `All`), `level`, `n`, `mean`,
`sd`, `median`, `q05`, `q25`, `q75` and `q95` of the per-sample widths.
With `cell_type = "both"`, a list with `each` (per cell type) and `all`
(pooled), each holding that return value; the QUASAR predictive draws
are generated once and shared by both.

## Details

Both QUASAR curves are built the way
[`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md)
builds its intervals. With `zero_handling = "hit"`, reading a curve at
the fit's `ci` level returns the empirical coverage of the stored
`ci_lower`/`ci_upper` and `pi_lower`/`pi_upper`; with the default
`"point_mass"` this holds wherever the true proportion is above zero
(see *True zeros*):

- CI: the analytic t-interval
  `mean +/- qt((1 + c) / 2, M - 1) * sqrt(epistemic_variance)`
  (Bootstrapped Deep Ensembles), exact at every level.

- PI: the central `c` quantile range of the Monte Carlo predictive
  draws. When the fit carries `pi_draws`
  (`quasar_predict(keep_draws = TRUE)`) those draws are used and the
  match is exact; otherwise new draws are generated and the match holds
  up to Monte Carlo noise.

For a single model, and for methods given as `mean` plus `sd`/`var`, the
check is `|gt - mean| <= qnorm((1 + c) / 2) * sd`.

Ground truth and intervals are paired by sample and cell-type name,
never by position when names are available. An unnamed prediction matrix
with the same row count inherits the ground-truth sample order.

## True zeros

An absent cell type has a true proportion of exactly 0, while a
predictive distribution for proportions puts a share of its mass at (or
practically at) 0. Such a truth is tied with that share and cannot be
ranked against it. `zero_handling` decides how it is scored, identically
for every method:

- `"point_mass"` (default):

  A truth at or below `zero_floor` times the method's mean counts as
  zero. The predictive mass at or below that floor is a point mass `p`
  at 0, and the truth's probability integral transform is spread evenly
  over `[0, p]` (the randomized PIT used for forecasts with a point mass
  at zero, e.g. precipitation). At level `c` the truth is credited with
  the share of `[0, p]` inside `[(1 - c) / 2, (1 + c) / 2]`. A
  calibrated method then follows the bisector, also on data with many
  absent cell types. The point mass is the share of draws at or below
  the floor (`draws`, QUASAR's Monte Carlo PI), the normal or t mass
  below it (`mean` plus `sd`/`var`, QUASAR's CI; i.e. the distribution
  censored at the floor, as clipping the lower bound at 0 does), or, for
  `interval_fn`, the `zero_mass` it returns or else the share read off
  the intervals at the requested `levels`. For `interval_fn` the floor
  is `zero_floor` times its `mean` when given, otherwise 0.

- `"hit"`:

  A truth is covered when it lies inside the interval. A lower bound at
  0 covers a true zero at every level at which the point mass exceeds
  the lower tail, so curves lie above the bisector on data with true
  zeros even for a calibrated method. Matches direct empirical scoring
  of the stored intervals when the same draws and interval construction
  are used.

Truths above the floor are scored the same way under both options.

## Missing values

A value is *affected* when the ground truth, the mean or the sd is `NA`,
`NaN` or `Inf`. `na_action` decides what happens, and the counts are
always reported per method and cell type unless `na_quiet = TRUE`:

- `"penalize"` (default):

  Count affected observations as not covered at every coverage level.
  The denominator remains the full `n`. Thus, failure to provide a valid
  interval is penalized.

- `"drop"`:

  Remove affected samples. The denominator shrinks to `n - affected`, so
  coverage refers only to samples for which a valid interval could be
  calculated.

- `"keep"`:

  Propagate `NA`; affected curves become `NA`.

- `"error"`:

  Report the counts, then stop.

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

# Single-cell reference used to simulate training pseudobulks.
sc_ref <- load_cov_imm("train")

# Independent test bulks and their known proportions.
pbulk <- load_cov_pbulk(1)
bulk <- pbulk$bulk_expression_profiles   # genes x samples
truth <- pbulk$ground_truth_proportions  # samples x cell types

# QUASAR simulates training pseudobulks from sc_ref internally.
fit <- quasar(
  bulk_e = bulk, ref = sc_ref,
  ct_name = "cell_type", patient_id_column = "donor_id",
  seed_num = 1
)
calibration <- quasar_picp_curve(
  fit, gt = truth, cell_type = "both", interval = c("pi", "ci"),
  width = TRUE, return_data = TRUE, progress = FALSE
)
calibration$each$plot
calibration$all$plot
calibration$all$metrics
calibration$all$width_table
} # }
```
