test_that("raw RNA and coordinates use the same barcode-keyed section IDs", {
    ex <- tcell_boundary_example
    spots <- rownames(ex$coords)
    group <- ifelse(ex$coords$x <= median(ex$coords$x), "left", "right")
    ex$coords$core_id <- group
    shuffled <- ex$counts[, rev(spots)]
    result <- refine_selective_boundaries(ex$weights, shuffled, ex$coords,
                                          section = group)
    automatic <- refine_selective_boundaries(ex$weights, ex$counts, ex$coords)
    expect_equal(result, automatic, tolerance = 1e-12)
    expect_identical(result$diagnostics$section, group)
    expect_true(all(group[match(result$edge_scores$left, spots)] ==
                    group[match(result$edge_scores$right, spots)]))
    nameless <- stats::setNames(group, spots)[-1L]
    expect_error(predict_rna_priors(shuffled, section = nameless),
                 "a section ID for every count column")
})

test_that("the precomputed input route accepts lower-case and mouse-style genes", {
    ex <- tcell_boundary_example
    stored <- refine_selective_boundaries(ex$weights, ex$counts, ex$coords,
                                          ex$v3_predictions)
    pr <- ex$v3_predictions
    pr$rna_pan_t_counts <- NULL
    full <- refine_selective_boundaries(ex$weights, ex$counts, ex$coords, pr)
    rownames(ex$counts) <- tolower(rownames(ex$counts))
    lower <- refine_selective_boundaries(ex$weights, ex$counts, ex$coords, pr)
    expect_equal(lower, full)
    expect_gt(nrow(stored$edges), 0L)
    expect_gt(nrow(lower$edges), 0L)
})
