test_that("refine_selective_boundaries conserves lineage totals and background weights", {
    data(tcell_boundary_example, package = "TCellBoundary")
    ex <- tcell_boundary_example
    res <- refine_selective_boundaries(
        weights = ex$weights,
        counts = ex$counts,
        coords = ex$coords,
        v3_predictions = ex$v3_predictions,
        anchor_counts = ex$anchor_counts,
        subtype_predictions = ex$subtype_predictions,
        section = ex$coords$core_id
    )
    expect_type(res, "list")
    expect_true(nrow(res$edges) > 0L)
    expect_true(any(res$diagnostics$updated))

    # Strict conservation of CD4 + CD8 mass and non-T weights
    orig_mass <- ex$weights[, "CD4"] + ex$weights[, "CD8"]
    new_mass <- res$weights[, "CD4"] + res$weights[, "CD8"]
    expect_equal(new_mass, orig_mass, tolerance = 1e-12)
    expect_equal(res$weights[, c("B_cell", "Myeloid")], ex$weights[, c("B_cell", "Myeloid")], tolerance = 1e-15)

    # Conditional subtype shares sum to refined parent lineage weights
    cand <- res$diagnostics$candidate
    cd4_sub <- rowSums(res$subtype_weights[, c("CD4_unresolved", "naive_CD4", "Treg"), drop = FALSE])
    cd8_sub <- rowSums(res$subtype_weights[, c("CD8_unresolved", "effector_CD8", "TRM_CD8"), drop = FALSE])
    expect_equal(unname(cd4_sub), unname(res$weights[cand, "CD4"]), tolerance = 1e-10)
    expect_equal(unname(cd8_sub), unname(res$weights[cand, "CD8"]), tolerance = 1e-10)
})

test_that("unsegmented native Visium mode (anchor_counts = NULL) preserves spot fractions while ranking edges", {
    data(tcell_boundary_example, package = "TCellBoundary")
    ex <- tcell_boundary_example
    res <- refine_selective_boundaries(
        weights = ex$weights,
        counts = ex$counts,
        coords = ex$coords,
        v3_predictions = ex$v3_predictions,
        anchor_counts = NULL,
        section = ex$coords$core_id
    )
    expect_true(nrow(res$edges) > 0L)
    expect_false(any(res$diagnostics$updated))
    expect_equal(res$weights, ex$weights, tolerance = 1e-15)
})
