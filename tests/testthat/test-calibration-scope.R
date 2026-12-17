test_that("calibration scope changes only the intended supported spots", {
    x <- tcell_boundary_example
    x$weights[1, c("CD4", "CD8")] <- 0
    x$v3_predictions$rna_pan_t_counts[2] <- 0
    run <- function(mode, anchors = x$anchor_counts) {
        refine_selective_boundaries(x$weights, x$counts, x$coords,
            x$v3_predictions, anchors, calibration_scope = mode)
    }
    base <- run("selective")
    for (mode in c("global", "adaptive")) {
        out <- run(mode)
        d <- out$diagnostics
        expect_identical(out$edges[, c("left", "right", "score")],
                         base$edges[, c("left", "right", "score")])
        ok <- d$anchor_supported & d$pair_mass >= 0.03 & d$rna_pan_t_counts > 0
        expected <- 0.75 * ok
        if (mode == "adaptive") {
            expected <- expected * d$rna_pan_t_counts / (d$rna_pan_t_counts + 1)
        }
        expect_equal(d$calibration_step, expected)
        expect_equal(d$refined[ok], d$baseline[ok] + expected[ok] * (d$anchor[ok] - d$baseline[ok]))
        expect_identical(out$weights[!ok, ], x$weights[!ok, ])
        expect_equal(rowSums(out$weights), rowSums(x$weights), tolerance = 1e-12)
        expect_identical(run(mode, NULL)$weights, x$weights)
    }
    expect_error(run("invalid"), "arg")
})

test_that("panel coverage and invalid measurements are visible", {
    x <- tcell_boundary_example
    counts <- as.matrix(x$counts)
    counts <- counts[rownames(counts) != "CD4", ]
    expect_warning(pr <- predict_rna_priors(counts, x$coords), "Missing lineage markers: CD4")
    expect_true("CD4" %in% attr(pr, "panel_coverage")$missing)
    counts["CD8A", 1] <- -1
    expect_error(predict_rna_priors(counts, x$coords), "finite and nonnegative")
})
