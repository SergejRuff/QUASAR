# Train a QUASAR ensemble

Fits neural networks to pseudobulk expression and known cell-type
proportions, optionally adapting to unlabeled target expression with
dual MixUp.

## Usage

``` r
quasar_train(
  pseudobulk,
  ground_truth,
  n_steps = 7500L,
  n_epochs = NULL,
  n_ensemble = 5L,
  architectures = list(m512 = list(encoder = c(512, 256), predictor = c(128, 64), dropout
    = c(0, 0, 0, 0))),
  retrain_fraction = 0.3,
  ci = 0.95,
  n_sim = 4000L,
  batch_size = 64L,
  shuffle_buffer = 1000L,
  lr = 1e-04,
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
  mixup_heterogeneity_threshold = 0.8
)
```

## Arguments

- pseudobulk:

  Numeric genes-by-samples training expression matrix. Row names
  identify genes. Supply the same expression scale used for prediction;
  [`quasar_normalize_bulks()`](https://sergejruff.github.io/QUASAR/reference/quasar_normalize_bulks.md)
  can prepare training and target matrices together.

- ground_truth:

  Numeric samples-by-cell-types matrix in the same sample order as the
  columns of pseudobulk. Columns name the cell types. A transposed
  matrix is accepted when its dimensions unambiguously identify the
  orientation. Rows must have positive mass and are normalized to sum to
  one during training.

- n_steps:

  Positive number of training iterations per member. Ignored when
  n_epochs is supplied.

- n_epochs:

  Optional positive number of epochs. Sets the iteration count to
  n_epochs times ceiling(number of training samples / batch_size).

- n_ensemble:

  Number of independently initialized members per architecture.

- architectures:

  Named list of architectures. Each entry contains encoder and predictor
  vectors of hidden-layer widths and a dropout vector with one
  probability per encoder and predictor layer, in that order.

- retrain_fraction:

  Fraction of training reserved for bootstrap refitting, in \[0, 1).
  With more than one member per architecture and a positive fraction,
  each member is refitted from its saved checkpoint using simulated
  targets.

- ci:

  Nominal interval coverage, between zero and one, stored for
  prediction.

- n_sim:

  Number of Monte Carlo predictive draws stored as the prediction
  default.

- batch_size:

  Training batch size, at least two.

- shuffle_buffer:

  Positive buffer size for sampling in iteration mode. Epoch mode
  instead traverses shuffled sample permutations.

- lr:

  Learning rate for the optimizer.

- log_every:

  Number of iterations between progress updates.

- device:

  A torch device or device string such as "cpu" or "cuda". NULL selects
  CUDA when available, otherwise CPU.

- seed:

  Optional seed for R and torch; member seeds are derived from it.

- verbose:

  Numeric verbosity; values at least one print progress.

- keep_training_data:

  Keep pseudobulk in the model's background field for later
  expected-gradient explanations.

- target_unlabeled:

  Optional genes-by-samples target matrix for adaptation. Gene names are
  aligned to pseudobulk; all training genes must be present. No target
  proportions are used in training.

- mixup_lambda_on, mixup_lambda_off:

  Two-element vectors bounding the target share in a mixed input when
  alignment is active or inactive, respectively.

- mixup_lambdas:

  Three nonnegative consistency weights for warm-up, mixing, and the
  final training phase. The first must be zero. NULL uses c(0, 15, 10).

- mixup_warmup:

  Fraction of training before mixing starts. Must be nonnegative and
  smaller than 1 - retrain_fraction.

- mixup_ema_decay, mixup_ema_warmup_decay:

  Exponential moving-average teacher decay after and during warm-up,
  respectively, each in \[0, 1).

- ot_weight:

  Nonnegative weight of the squared grand-mean embedding alignment loss
  along the source/mixed/target chain.

- precision_weight:

  Nonnegative penalty weight on the shared precision of the extended
  flexible Dirichlet head.

- alignment:

  Enable cohort-gated embedding alignment when target data are supplied
  and ot_weight is positive.

- mixup_target:

  Either "student" (default), using the student's target predictions, or
  "teacher", using the moving-average teacher predictions.

- mixup_heterogeneity_threshold:

  Cohort shift-similarity threshold for enabling alignment. The decision
  is made once after warm-up. Cohorts with fewer than three target
  samples are assigned similarity one.

## Value

A list identified by quasar_object = "quasar_model", containing members,
members_retrained, celltypes, genes, n_members, uncertainty,
retrain_fraction, ci, n_sim, schedule, train_args, device, and
background. Each member contains its network, optimization state, loss
histories, and checkpoint information. Use
[`quasar_predict()`](https://sergejruff.github.io/QUASAR/reference/quasar_predict.md)
to obtain proportions and intervals, and
[`quasar_shap()`](https://sergejruff.github.io/QUASAR/reference/quasar_shap.md)
to explain the trained ensemble.

## Details

Inputs are converted to dense matrices. Ground-truth rows must already
match pseudobulk columns; training does not reorder them by sample name.
Each network clamps expression to nonnegative values, applies log1p, and
scales each sample by its range. The proportion mean is trained with a
KL loss. An extended flexible Dirichlet head learns uncertainty with a
separate gradient path.

Training uses Adam during warm-up and a schedule-free AdamW update
afterwards. Bootstrap refits estimate an additional component of
epistemic uncertainty. Total ensemble size is n_ensemble times the
number of architectures.

## Example data

The examples use
[QuasarDeconData](https://github.com/SergejRuff/QuasarDeconData).
Install it with `pak::pak("SergejRuff/QuasarDeconData")`. Data loading
and model fitting are not run automatically.

## See also

[`quasar()`](https://sergejruff.github.io/QUASAR/reference/quasar.md),
[`quasar_normalize_bulks()`](https://sergejruff.github.io/QUASAR/reference/quasar_normalize_bulks.md)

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

# For the lower-level training API, simulate training data from sc_ref.
training <- quasar_sim_bulk(
  sc_ref, cell_type_column = "cell_type", patient_id_column = "donor_id",
  seet = 1
)
norm <- quasar_normalize_bulks(training$bulk_expression_profiles, bulk)
model <- quasar_train(
  pseudobulk = norm$pseudobulk_norm,
  ground_truth = training$ground_truth_proportions,
  target_unlabeled = norm$target_norm, seed = 1
)
quasar_print_model(model)
} # }
```
