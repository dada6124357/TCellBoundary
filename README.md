# TCellBoundary

TCellBoundary reranks neighboring spots with small differences in the fitted
CD8 share within CD4 and CD8 T cells. It works downstream of a fitted
deconvolution model. With supported within-section RNA anchors, it also
updates the CD8 share at called endpoints while preserving total CD4 + CD8
weight and every other fitted weight.

## Install from a source release

Use R 4.4 or later and a compatible version of Matrix (>= 1.7-0).
Run the following from the directory containing the downloaded archive.

```r
install.packages(c("Matrix", "RANN"))  # if missing or outdated
install.packages("TCellBoundary_0.3.0.tar.gz", repos = NULL, type = "source")
```

## Run the bundled example

```r
library(TCellBoundary)
x <- tcell_boundary_example
fit <- refine_selective_boundaries(x$weights, x$counts, x$coords)
head(fit$edges)
stopifnot(identical(fit$weights, x$weights))
calibrated <- refine_selective_boundaries(
    x$weights, x$counts, x$coords, anchor_counts = x$anchor_counts
)
sum(calibrated$diagnostics$updated)
plot_tcell_boundaries(calibrated, panel = "comparison")
```

Match spot IDs across weight rows, count columns and coordinate rows.
Use gene symbols as count row names. Supply section identifiers for multiple
sections and a radius consistent with your coordinate units. For a pre-fitted
original GitHub spacexr RCTD full-mode S4 object, see
`?refine_rctd_selective_boundaries`. Matrix inputs also support weights
exported from other tools. See `?refine_seurat_boundaries` and
`?refine_spe_boundaries` for optional object adapters.

## Reproducing the study

The raw-count route computes RNA estimates in R from the bundled profiles.
To replay the paper, use the archived upstream fits, frozen
`v3_predictions`, spatial graph settings and same-section anchor tables
where available. Optional `subtype_predictions` are conditional shares
computed separately. The research Python scripts in the source repository
are excluded from the installable archive. The R workflow runs without Python.
