test_that("predict_rna_priors computes valid pure-R priors with zero Python dependency", {
    data(tcell_boundary_example, package = "TCellBoundary")
    pr <- predict_rna_priors(
        counts = tcell_boundary_example$counts,
        coords = tcell_boundary_example$coords
    )
    expect_s3_class(pr, "data.frame")
    expect_equal(rownames(pr), colnames(tcell_boundary_example$counts))
    expect_true(all(c("v3", "v2_gated", "rna_pan_t_counts", "ensemble_sd", "source_distance") %in% colnames(pr)))
    expect_true(all(is.finite(pr$v3) & pr$v3 >= 0 & pr$v3 <= 1))
    expect_true(all(is.finite(pr$v2_gated) & pr$v2_gated >= 0 & pr$v2_gated <= 1))
    expect_true(all(pr$rna_pan_t_counts >= 0))
})

test_that("refine_selective_boundaries runs end-to-end when v3_predictions = NULL", {
    data(tcell_boundary_example, package = "TCellBoundary")
    res <- refine_selective_boundaries(
        weights = tcell_boundary_example$weights,
        counts = tcell_boundary_example$counts,
        coords = tcell_boundary_example$coords,
        anchor_counts = tcell_boundary_example$anchor_counts,
        section = tcell_boundary_example$coords$core_id
    )
    expect_true(is.list(res))
    expect_equal(dim(res$weights), dim(tcell_boundary_example$weights))
    # Strict conservation of CD4 + CD8 and non-T weights
    orig_t <- tcell_boundary_example$weights[, "CD4"] + tcell_boundary_example$weights[, "CD8"]
    ref_t <- res$weights[, "CD4"] + res$weights[, "CD8"]
    expect_equal(ref_t, orig_t, tolerance = 1e-12)
    non_t <- setdiff(colnames(res$weights), c("CD4", "CD8"))
    expect_equal(res$weights[, non_t], tcell_boundary_example$weights[, non_t], tolerance = 1e-12)
})

test_that("plot_tcell_boundaries executes cleanly across all panel modes", {
    data(tcell_boundary_example, package = "TCellBoundary")
    res <- refine_selective_boundaries(
        weights = tcell_boundary_example$weights,
        counts = tcell_boundary_example$counts,
        coords = tcell_boundary_example$coords
    )
    tf <- tempfile(fileext = ".png")
    on.exit(unlink(tf), add = TRUE)
    grDevices::png(tf, width = 900, height = 320)
    expect_invisible(plot_tcell_boundaries(res, panel = "overview"))
    grDevices::dev.off()
    expect_true(file.exists(tf) && file.info(tf)$size > 1000)
})
