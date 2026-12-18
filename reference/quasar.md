# Deconvolve bulk expression with QUASAR

Prepares a single-cell reference or precomputed pseudobulks, normalizes
the training and target matrices, trains an ensemble, and predicts
cell-type proportions with uncertainty. Expected-gradient explanations
are optional.

## Usage

``` r
quasar(
  bulk_e,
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
  retrain_fraction = 0.3,
  precision_weight = 0.01,
  n_sim = 10000L,
  device = NULL,
  architectures = list(m512 = list(encoder = c(512, 256), predictor = c(128, 64), dropout
    = c(0, 0, 0, 0))),
  shap = FALSE,
  shap_n_explain = 1000L,
  shap_n_background = 1000L,
  shap_n_samples = 200L,
  shap_explain_on = c("bulk", "pseudobulk"),
  shap_keep_genes = "top",
  shap_keep_top_genes = 300L,
  shap_target = c("distribution", "logits"),
  ...
)
```

## Arguments

- bulk_e:

  Numeric genes-by-samples target expression matrix with gene row names
  and sample column names.

- ref:

  A Seurat, SingleCellExperiment, or SummarizedExperiment reference; a
  list with expression (genes by cells) and metadata; or precomputed
  training data with bulk_expression_profiles (genes by samples) and
  ground_truth_proportions (samples by cell types).

- ct_name:

  Cell-type metadata column for a single-cell reference, such as
  "cell_type". This is passed as cell_type_column to
  [`quasar_sim_bulk()`](https://sergejruff.github.io/QUASAR/reference/quasar_sim_bulk.md).
  Not required for precomputed pseudobulks.

- patient_id_column:

  Optional donor metadata column, such as "donor_id", passed to
  [`quasar_sim_bulk()`](https://sergejruff.github.io/QUASAR/reference/quasar_sim_bulk.md)
  for donor-aware sampling.

- n_ensemble:

  Number of independently initialized members per architecture.

- n_bulk_samples:

  Number of simulated training pseudobulks. NULL uses 1000 times the
  number of cell types. Ignored for precomputed pseudobulks.

- cells_per_bulk:

  Target number of cells per simulated pseudobulk. Ignored for
  precomputed pseudobulks.

- n_steps:

  Positive number of training iterations per member. Ignored when
  n_epochs is supplied.

- n_epochs:

  Optional positive number of epochs. Sets the iteration count to
  n_epochs times ceiling(number of training samples / batch_size).

- seed_num:

  Optional seed for simulation, training, and explanations.

- verbose:

  Numeric verbosity; values at least one print progress.

- var_cutoff:

  Numeric variance threshold applied only to the target matrix before
  normalization. Genes with variance strictly greater than this value
  are retained. Default is 0.1; NULL disables variance filtering.

- normalization:

  Character string specifying "cpm" (the default) for counts per million
  per sample, or "none" for no normalization.

- microarray_reverse_log2p1:

  Logical. If TRUE, transform target values using 2^x - 1 and set
  negative values to zero before filtering and normalization. Default is
  FALSE.

- remove_gene_groups:

  Named list specifying genes to remove from both matrices, or NULL (the
  default) to disable gene-group removal. Allowed entries are mt and
  rib, each containing case-sensitive regular expressions matched
  against gene names, and other, containing exact gene names. Omitted or
  NULL entries are skipped. For example, list(mt = "^MT-", rib =
  "^RP\[SL\]", other = c("MALAT1")) removes matching mitochondrial,
  ribosomal, and explicitly named genes.

- ci:

  Nominal interval coverage, between zero and one, stored for
  prediction.

- retrain_fraction:

  Fraction of training reserved for bootstrap refitting, in \[0, 1).
  With more than one member per architecture and a positive fraction,
  each member is refitted from its saved checkpoint using simulated
  targets.

- precision_weight:

  Nonnegative penalty weight on the shared precision of the extended
  flexible Dirichlet head.

- n_sim:

  Number of Monte Carlo predictive draws stored as the prediction
  default.

- device:

  A torch device or device string such as "cpu" or "cuda". NULL selects
  CUDA when available, otherwise CPU.

- architectures:

  Named list of architectures. Each entry contains encoder and predictor
  vectors of hidden-layer widths and a dropout vector with one
  probability per encoder and predictor layer, in that order.

- shap:

  Compute expected-gradient explanations after prediction.

- shap_n_explain:

  Maximum number of samples to explain.

- shap_n_background:

  Maximum number of training background samples.

- shap_n_samples:

  Number of background/interpolation draws per explained sample in the
  expected-gradient calculation.

- shap_explain_on:

  Explain target "bulk" samples or training "pseudobulk" samples. Both
  use training pseudobulks as the background.

- shap_keep_genes:

  Either "top", "all", or a character vector of genes whose per-sample
  attributions should be retained.

- shap_keep_top_genes:

  Number of top genes per cell type retained when shap_keep_genes is
  "top"; their union is selected using the first member.

- shap_target:

  Explain "distribution" (mean, variance, and negative Beta-marginal KL
  divergence) or "logits" (mean logits before softmax).

- ...:

  Additional arguments to
  [`quasar_train()`](https://sergejruff.github.io/QUASAR/reference/quasar_train.md),
  such as batch_size, lr, or mixup_target. Do not repeat arguments
  already supplied by this wrapper, including log_every,
  target_unlabeled, seed, and the named arguments above.

## Value

A list identified by quasar_object = "quasar_fit". Includes all
prediction fields described in
[`quasar_predict()`](https://sergejruff.github.io/QUASAR/reference/quasar_predict.md),
plus model (the trained ensemble), shap (explanations or NULL), pb
(training pseudobulks and truth), bulks (the result of
[`quasar_normalize_bulks()`](https://sergejruff.github.io/QUASAR/reference/quasar_normalize_bulks.md)),
gt_prop (training truth), normalization, and train_args. gt_prop
describes training samples, not the target samples; supply target truth
separately when evaluating predictions.

## Details

Single-cell input is converted to expression and metadata before
simulation. The single-cell path first restricts the reference to
nonzero genes shared with the target. Precomputed pseudobulks bypass
simulation. Target variance filtering and optional gene-group removal
follow
[`quasar_normalize_bulks()`](https://sergejruff.github.io/QUASAR/reference/quasar_normalize_bulks.md).
The target expression is also supplied to training for unlabeled
adaptation.

## Example data

The examples use
[QuasarDeconData](https://github.com/SergejRuff/QuasarDeconData).
Install it with `pak::pak("SergejRuff/QuasarDeconData")`. Data loading
and model fitting are not run automatically.

## See also

[`quasar_train()`](https://sergejruff.github.io/QUASAR/reference/quasar_train.md),
[`quasar_predict()`](https://sergejruff.github.io/QUASAR/reference/quasar_predict.md),
[`quasar_add_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_add_shap.md)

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
sc_ref
table(sc_ref$cell_type)

# QUASAR simulates training pseudobulks from sc_ref internally.
fit <- quasar(
  bulk_e = bulk, ref = sc_ref,
  ct_name = "cell_type", patient_id_column = "donor_id",
  seed_num = 1
)
head(fit$cell_proportions)
} # }
```
