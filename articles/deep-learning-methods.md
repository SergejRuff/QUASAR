# R implementations of deep learning methods

## Why these exist

Most deep-learning deconvolution tools are available only in Python.
Many wet-lab researchers work in R but not Python, which puts these
methods out of reach of the environments where the rest of their
transcriptomics analysis happens — preprocessing, visualisation,
statistics, functional interpretation, and the `Seurat` and
`SingleCellExperiment` structures those depend on.

This package provides native R implementations of Scaden, TAPE, DISSECT,
and OmicsTweezer, written in `torch` for R. They accept `Seurat` and
`SingleCellExperiment` objects directly and support GPU acceleration
through the same `device` argument.

## The shared workflow

All four follow the same four stages:

| Stage | Scaden | TAPE | DISSECT | OmicsTweezer |
|----|----|----|----|----|
| Simulate | [`scaden_sim_pb()`](https://sergejruff.github.io/QUASAR/reference/scaden_sim_pb.md) | [`tape_simulate()`](https://sergejruff.github.io/QUASAR/reference/tape_simulate.md) | [`dissect_simulate()`](https://sergejruff.github.io/QUASAR/reference/dissect_simulate.md) | [`omics_simulate()`](https://sergejruff.github.io/QUASAR/reference/omics_simulate.md) |
| Process | [`scaden_process()`](https://sergejruff.github.io/QUASAR/reference/scaden_process.md) | [`tape_process()`](https://sergejruff.github.io/QUASAR/reference/tape_process.md) | [`dissect_process()`](https://sergejruff.github.io/QUASAR/reference/dissect_process.md) | [`omics_process()`](https://sergejruff.github.io/QUASAR/reference/omics_process.md) |
| Train | [`scaden()`](https://sergejruff.github.io/QUASAR/reference/scaden.md) | [`tape_train()`](https://sergejruff.github.io/QUASAR/reference/tape_train.md) | [`dissect_prop()`](https://sergejruff.github.io/QUASAR/reference/dissect_prop.md) | [`omics_train()`](https://sergejruff.github.io/QUASAR/reference/omics_train.md) |
| Predict | [`scaden_predict()`](https://sergejruff.github.io/QUASAR/reference/scaden_predict.md) | [`tape_predict()`](https://sergejruff.github.io/QUASAR/reference/tape_predict.md) | (returned by train) | [`omics_predict()`](https://sergejruff.github.io/QUASAR/reference/omics_predict.md) |
| Wrapper | — | [`tape()`](https://sergejruff.github.io/QUASAR/reference/tape.md) | [`dissect()`](https://sergejruff.github.io/QUASAR/reference/dissect.md) | [`omics_tweezer()`](https://sergejruff.github.io/QUASAR/reference/omics_tweezer.md) |

Each method has its own page with a full worked example:

- **Scaden** — a three-model MLP ensemble. The simplest of the four and
  a reasonable first thing to run.
- **TAPE** — an autoencoder with a tissue-adaptive refinement stage that
  tunes the model on the target bulk data itself.
- **DISSECT** — semi-supervised consistency regularization, plus
  optional cell-type-specific expression estimation.
- **OmicsTweezer** — domain adaptation aligning simulated and real
  samples in a shared embedding space.

## Input conventions

Two things trip people up when moving between methods.

**Bulk orientation.**
[`tape_process()`](https://sergejruff.github.io/QUASAR/reference/tape_process.md),
[`omics_process()`](https://sergejruff.github.io/QUASAR/reference/omics_process.md),
and
[`dissect_process()`](https://sergejruff.github.io/QUASAR/reference/dissect_process.md)
expect a **genes × samples** matrix.
[`scaden_process()`](https://sergejruff.github.io/QUASAR/reference/scaden_process.md)
infers orientation from the gene names, so either layout works there.

**The cell-type column.** Defaults differ: `"CellType"` for TAPE and
OmicsTweezer, `"celltype"` for DISSECT, and none at all for Scaden,
which requires `celltype_col` explicitly. Pass it explicitly in every
case and the question disappears.

## Fidelity to the originals

Agreement with the Python implementations was evaluated using ten
independent model runs across ten COVID-19 pseudo-bulk datasets, with
both versions receiving identical training and test data — 100 matched
prediction sets per method.

![R versus Python predictions and benchmark performance for Scaden, TAPE
in overall and per-sample adaptation modes, DISSECT, and
OmicsTweezer.](figures/r_python_comparison.png)

Prediction concordance and performance equivalence between R and Python
implementations. (A-E) Agreement of predicted cell-type proportions
across ten datasets and ten independent runs per dataset. (F-H) Accuracy
against known proportions, measured by Pearson correlation, RMSE, and
JSD. (I-K) Mean paired R-Python differences with 95% confidence
intervals; dashed lines mark the ±0.01 equivalence margin.

Correlations between R and Python predictions ranged from 0.959 for TAPE
in overall adaptation mode to 0.997 for DISSECT, with mean absolute
errors (MAE) between 0.006 and 0.019. Accuracy against known proportions
was also preserved: mean paired R-Python differences in Pearson
correlation, RMSE, and JSD were below 0.005, and their 95% confidence
intervals remained within the ±0.01 equivalence margin.

An absolute difference of 0.01 in a cell-type proportion corresponds to
one percentage point and is most consequential for populations below 1%.
The original Python implementations already showed limited reliability
in this abundance range, so cross-language discrepancies were unlikely
to be the dominant error source. R and Python performance distributions
were similar for most methods (panels F-H), with the clearest difference
observed for TAPE in Pearson correlation.

To distinguish implementation differences from stochastic refitting, we
compared R-Python variation with repeated runs within each
implementation. Cross-language variation did not exceed within-language
variation: the remaining R-Python differences were no larger than those
obtained by rerunning the same implementation. This supports inherent
run-to-run variability as the explanation for the remaining
discrepancies, with no evidence of additional systematic variation
introduced by the R implementations. TAPE showed the greatest run-to-run
variation in both languages.

## Comparing methods

Since all four return a samples × cell-types matrix with matching names,
comparison is a matter of collecting them:

``` r

preds <- list(
  scaden       = scaden_pred$average_output,
  tape         = tape_res$pred,
  dissect      = dissect_prop_res$fractions,
  omicstweezer = ot_pred
)

rmse_table <- sapply(preds, function(p) {
  quasar_prop_metrics(p, truth)$cell_type_rmse
})

round(rmse_table, 4)
```

See **Utilities** for what
[`quasar_prop_metrics()`](https://sergejruff.github.io/QUASAR/reference/quasar_prop_metrics.md)
returns.

## References

- Menden, K., Marouf, M., Oller, S., Dalmia, A., Magruder, D. S.,
  Kloiber, K., … & Bonn, S. (2020). Deep learning-based cell composition
  analysis from tissue expression profiles. *Science Advances*, 6(30),
  eaba2619.
- Chen, Y., Wang, Y., Chen, Y., Cheng, Y., Wei, Y., Li, Y., Wang, J.,
  Wei, Y., Chan, T.-F., & Li, Y. (2022). Deep autoencoder for
  interpretable tissue-adaptive deconvolution and cell-type-specific
  gene analysis. *Nature Communications*, 13(1), 6735.
- Khatri, R., Machart, P., & Bonn, S. (2024). DISSECT: deep
  semi-supervised consistency regularization for accurate cell type
  fraction and gene expression estimation. *Genome Biology*, 25(1), 112.
- Yang, X., Zhao, F., Ren, T., Chen, C., Byrne, K. T., Danilov, A. V., …
  & Xia, Z. (2025). OmicsTweezer: A distribution-independent cell
  deconvolution model for multi-omics data. *Cell Genomics*, 5(9).

If you use any of these R implementations, cite both the [QUASAR
preprint](https://doi.org/10.64898/2026.12.18.775067) and the original
publication of the method.
