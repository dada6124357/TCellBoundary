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
install.packages("TCellBoundary_0.4.0.tar.gz", repos = NULL, type = "source")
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

## Choosing an output

Use `fit$edges` for selected pairs and `fit$edge_scores$score` for ranking.
Recomputing contrasts from `fit$weights` measures a separate endpoint.
For a panel diagnostic, inspect `attr(predict_rna_priors(x$counts, x$coords), "panel_coverage")`.

The default `calibration_scope = "selective"` updates called endpoints only.
In 0.4.0, `"global"` extends calibration to spots with positive pan-T counts
and at least 3% fitted CD4 + CD8 weight. The exploratory `"adaptive"` mode
uses that same set and scales the step by n/(n+1) for n pan-T counts.
All modes require supported anchors in the spot's section. Inspect
`diagnostics$updated` for changed spots and `diagnostics$boundary` for called
endpoints. The wider modes can change many more spots.

## Reproducing the study

We reproduced all 48 section-tool comparisons with
[TCellBoundary v0.4.0](https://doi.org/10.5281/zenodo.25337901)
using archived RNA predictions. We also ran all 36 primary comparisons
from raw counts in R with `v3_predictions = NULL`. For pan-T gating,
five sections required measured CD247, TRAC, TRBC1 and TRBC2 counts
in addition to the shared 164-gene matrix. Align these counts by spot.
For Crowell A2, the shared matrix captured the observed pan-T signal.

To replay the paper, use the archived upstream fits, frozen
`v3_predictions`, spatial graph settings and same-section anchor tables
where available. Optional `subtype_predictions` are conditional shares
computed separately. The benchmark inputs and Python scoring scripts
are separate from the installable R package.
