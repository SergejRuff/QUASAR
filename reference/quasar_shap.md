# Explain a QUASAR ensemble with expected gradients

Estimates gene attributions along paths from sampled training
backgrounds to selected samples, using gradients of each ensemble
member. Reports global importance, direction of effects, and
disagreement among members.

## Usage

``` r
quasar_shap(
  model,
  bulk_matrix = NULL,
  background_matrix = NULL,
  genes = NULL,
  celltypes = NULL,
  n_explain = 200L,
  n_background = 200L,
  n_samples = 50L,
  keep_genes = "top",
  keep_top_genes = 300L,
  per_sample_sd = TRUE,
  explain_on = "bulk",
  target = c("distribution", "logits"),
  chunk_size = 8L,
  seed = NULL,
  verbose = 1
)
```

## Arguments

- model:

  A model from
  [`quasar_train()`](https://sergejruff.github.io/QUASAR/reference/quasar_train.md)
  or a fit from
  [`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md).

- bulk_matrix:

  Genes-by-samples expression matrix to explain, on the training
  expression scale. NULL uses the background matrix.

- background_matrix:

  Genes-by-samples background matrix. NULL uses model\$background,
  retained by quasar_train(keep_training_data = TRUE).

- genes:

  Optional gene labels in model input order; defaults to model\$genes.
  This labels outputs, rather than selecting a subset of input genes.

- celltypes:

  Optional output labels in model cell-type order; defaults to
  model\$celltypes. Supply one label per output.

- n_explain, n_background:

  Maximum number of explained and background samples, respectively; each
  is sampled without replacement.

- n_samples:

  Number of random background/interpolation draws per explained sample
  used to approximate expected gradients.

- keep_genes:

  Either "top", "all", or gene names to retain in local attribution
  arrays. Global summaries always include all input genes.

- keep_top_genes:

  Number of top genes per cell type whose union is retained for
  keep_genes = "top", based on the first member's mean absolute
  attribution.

- per_sample_sd:

  Compute the mean across samples of the between-member attribution
  standard deviation. FALSE leaves member_sd and related agreement
  summaries unavailable (NA).

- explain_on:

  Descriptive label stored in settings, usually "bulk" or "pseudobulk".
  It does not select the input matrix in this function.

- target:

  Either "distribution" to explain predicted mean, marginal variance,
  and negative Beta-marginal KL divergence, or "logits" to explain the
  first cell-type logits before softmax.

- chunk_size:

  Number of explained samples processed together.

- seed:

  Optional random seed for R and torch.

- verbose:

  Numeric verbosity; values at least one print progress.

## Value

A list identified by quasar_object = "quasar_shap", containing:

- mean_shap, mean_abs_shap:

  Genes-by-cell-types signed and absolute attribution summaries,
  averaged across samples and members.

- sd_between, member_sd:

  Between-member standard deviation of global signed means, and the
  average per-sample between-member standard deviation.

- phi:

  Local array: explained samples by retained genes by cell types by
  members. Contains negative-KL attributions or logit attributions.

- phi_mean, phi_uncertainty:

  Local mean and variance attribution arrays for distribution targets;
  NULL for logit targets.

- mean_effect, uncertainty_effect:

  Global signed mean and variance effects, with corresponding \_abs,
  \_sd_between, and \_member_sd summaries. These are NA for logit
  targets.

- per_member_mean, per_member_absmean:

  Per-member global summaries; per_member_mean_effect and
  per_member_uncertainty_effect provide the distribution-specific signed
  summaries.

- ranking:

  Long data frame with gene and cell_type, importance, spread, effect
  and agreement summaries, retained status, and rank.

- expression:

  Normalized explained expression for retained genes, with samples in
  rows.

- genes, phi_genes, cell_types, samples:

  Full gene labels, retained gene labels, cell-type labels, and
  explained sample names.

- explicand_idx, background_idx, settings:

  Selected column indices into the supplied matrices and explanation
  settings.

## Details

Expression is aligned to model genes, then transformed using the
network's log1p and per-sample range scaling. Attributions are computed
in this normalized input space. For distribution targets, Beta marginals
match the mean and variance of the extended flexible Dirichlet
predictions. The KL target compares an interpolated input with the
explained sample's fixed predictive marginal.

Positive mean or uncertainty effects indicate increases relative to the
sampled backgrounds. They describe model behavior, not causal gene
effects. The bootstrap refits are not included in explanation averaging.
With one ensemble member, between-member spread and agreement summaries
are NA.

## Example data

The examples use
[QuasarDeconData](https://github.com/SergejRuff/QuasarDeconData).
Install it with `pak::pak("SergejRuff/QuasarDeconData")`. Data loading
and model fitting are not run automatically.

## See also

[`quasar_add_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_add_shap.md),
[`quasar_shap_top()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap_top.md),
[`quasar_shap_local_matrix()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap_local_matrix.md)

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
explanation <- quasar_shap(
  fit, bulk_matrix = fit$bulks$target_norm,
  n_explain = 5, n_background = 10, n_samples = 10,
  keep_top_genes = 20, seed = 1
)
quasar_shap_top(explanation)
} # }
```
