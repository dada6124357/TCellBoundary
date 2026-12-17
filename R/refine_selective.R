#' Selective boundary reranking and within-section RNA anchor calibration
#'
#' Post-processes any upstream spatial transcriptomics deconvolution weight
#' matrix to detect and calibrate CD4/CD8 T-cell composition boundaries among
#' adjacent spot pairs with weak upstream contrasts (\code{|delta| < 0.25}).
#' Strictly conserves combined \code{CD4 + CD8} weight and leaves all non-target
#' cell-type weights unchanged.
#'
#' @param weights Numeric matrix (spots x cell types) of nonnegative upstream
#'   deconvolution weights with unique rownames (spot IDs) and colnames (cell
#'   types).
#' @param counts Optional raw RNA count matrix (genes x spots) used to compute
#'   pan-T RNA totals when \code{v3_predictions} does not already contain
#'   \code{rna_pan_t_counts}.
#' @param coords Data frame or matrix of spatial coordinates with spot IDs as
#'   rownames and numeric columns \code{x} and \code{y}.
#' @param v3_predictions Optional data frame aligned by spot ID providing RNA
#'   lineage estimates (\code{v3} / \code{CD8_within_typed_T}, optional
#'   \code{v2_gated}, optional \code{rna_pan_t_counts}). When \code{NULL}
#'   (default), \code{\link{predict_rna_priors}} automatically computes frozen
#'   local and domain-adapted RNA estimates directly from \code{counts} in pure
#'   R with no Python dependency.
#' @param anchor_counts Optional matrix or data frame of within-section RNA
#'   anchor counts (\code{CD4_core}, \code{CD8_core}, \code{CD4_soft},
#'   \code{CD8_soft}) aligned by spot ID. Set to \code{NULL} for unsegmented
#'   native Visium data to perform edge reranking while preserving upstream spot
#'   proportions.
#' @param subtype_predictions Optional data frame of conditional within-lineage
#'   subtype shares aligned by spot ID.
#' @param target Character vector of length 2 naming the CD4 and CD8 columns in
#'   \code{weights}, in that order. Defaults to \code{c("CD4", "CD8")}.
#' @param section Optional section IDs in coordinate-row order, or a vector
#'   named by spot ID. If omitted, uses \code{coords$core_id} when available
#'   and otherwise treats all spots as one section.
#' @param radius Optional positive neighbor distance cutoff in coordinate units.
#'   Defaults to \code{1.43 * median(nearest_neighbor_dist)} per section.
#' @param strength Numeric scalar in \code{[0, 1]} controlling the step size
#'   toward the calibrated lineage prior at selected spots. Defaults
#'   to \code{0.75}.
#' @param subtype_method Character string specifying the subtype prediction
#'   suffix passed to \code{\link{split_boundary_subtypes}}. Defaults to
#'   \code{"exchange"}.
#' @param calibration_scope Which spots can receive a calibrated fraction.
#'   \code{"selective"} uses called endpoints. \code{"global"} uses all spots
#'   with at least 3 percent fitted CD4 + CD8 mass and positive pan-T counts.
#'   \code{"adaptive"} uses the same spots with step size multiplied by
#'   \code{n / (n + 1)}, where n is the spot's pan-T RNA count. This exploratory
#'   depth weight is a heuristic. All modes require section anchor support.
#'   Edge selection and subtype allocation use called endpoints in all modes.
#' @return A list containing:
#' \describe{
#'   \item{weights}{Refined spot-by-cell-type weight matrix conserving
#'     \code{CD4 + CD8} totals and all non-target weights.}
#'   \item{diagnostics}{Per-spot data frame with coordinates, baseline and
#'     refined CD8 fractions, anchor support, and boundary/update flags.}
#'   \item{edges}{Data frame of called weak edges with ranking scores and
#'     signed endpoint differences.}
#'   \item{edge_scores}{Full-graph data frame of all spatial neighbor edges with
#'     unified ranking scores.}
#'   \item{target}{Character vector of the two target lineage names.}
#'   \item{subtype_weights}{Optional matrix of conditional fine-subtype weights
#'     at boundary spots (present when \code{subtype_predictions} is supplied).}
#'   \item{dp_within_modeled_T}{Optional named numeric vector of double-positive
#'     scores (present when \code{subtype_predictions} is supplied).}
#'   \item{supported_subtypes}{Optional character vector of enabled subtypes.}
#' }
#' @examples
#' data(tcell_boundary_example)
#' res <- refine_selective_boundaries(
#'     weights = tcell_boundary_example$weights,
#'     counts = tcell_boundary_example$counts,
#'     coords = tcell_boundary_example$coords,
#'     v3_predictions = tcell_boundary_example$v3_predictions,
#'     anchor_counts = tcell_boundary_example$anchor_counts,
#'     section = tcell_boundary_example$coords$core_id
#' )
#' head(res$edges)
#' summary(res$diagnostics$refined - res$diagnostics$baseline)
#' @export
refine_selective_boundaries <- function(weights, counts = NULL, coords, v3_predictions = NULL,
                                        anchor_counts = NULL, subtype_predictions = NULL,
                                        target = c("CD4", "CD8"), section = NULL, radius = NULL,
                                        strength = 0.75, subtype_method = "exchange",
                                        calibration_scope = c("selective", "global", "adaptive")) {
    calibration_scope <- match.arg(calibration_scope)
    weights <- as.matrix(weights)
    coords <- as.data.frame(coords)
    if (is.null(section)) section <- coords[["core_id"]]
    if (!is.null(section) && is.null(names(section))) {
        if (length(section) != nrow(coords)) stop("Section IDs must match the coordinates.")
        names(section) <- rownames(coords)
    }
    if (is.null(v3_predictions)) {
        if (is.null(counts)) {
            stop("Supply either precomputed v3_predictions or a raw RNA counts matrix.")
        }
        v3_predictions <- predict_rna_priors(counts = counts, coords = coords, section = section)
    }
    predictions <- as.data.frame(v3_predictions)
    if (is.null(predictions[["v3"]])) {
        predictions[["v3"]] <- predictions[["CD8_within_typed_T"]]
    }
    if (is.null(predictions[["rna_pan_t_counts"]])) {
        if (is.null(counts)) {
            stop("Supply raw RNA counts or a precomputed rna_pan_t_counts column.")
        }
        pan <- c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2", "CD247")
        if (!all(rownames(predictions) %in% colnames(counts))) {
            stop("Supply raw RNA columns or pan-T counts for every prediction.")
        }
        features <- which(toupper(as.character(rownames(counts))) %in% pan)
        predictions[["rna_pan_t_counts"]] <- Matrix::colSums(
            counts[features, rownames(predictions), drop = FALSE]
        )
    }

    diagnostics <- align_boundary_inputs(weights, coords, predictions, target, section, radius, strength)
    spots <- rownames(diagnostics)
    predictions <- predictions[spots, , drop = FALSE]
    local <- predictions[["v2_gated"]]
    if (is.null(local)) local <- diagnostics$v3
    if (!is.numeric(local) || any(!is.finite(local) | local < 0 | local > 1)) {
        stop("Supply finite local CD8 fractions between zero and one.")
    }
    adapted <- section_v3_proposal(predictions)
    baseline <- ifelse(is.na(diagnostics$baseline), 0.5, diagnostics$baseline)
    geometry <- boundary_edges(as.matrix(diagnostics[, c("x", "y")]), diagnostics$section, radius)
    left <- geometry[, 1L]
    right <- geometry[, 2L]
    initial <- baseline[right] - baseline[left]
    weak <- abs(initial) < 0.25
    pan_supported <- diagnostics$pair_mass >= 0.03 & diagnostics$rna_pan_t_counts > 0
    eligible <- pan_supported[left] & pan_supported[right]

    local <- pool_boundary_prior(local, left[eligible], right[eligible])
    adapted <- pool_boundary_prior(adapted, left[eligible], right[eligible])
    local_difference <- local[right] - local[left]
    adapted_difference <- adapted[right] - adapted[left]
    baseline_floor <- ifelse(weak, 0.07, 0.35) * abs(initial)
    score <- baseline_floor
    called <- rep(FALSE, length(left))

    for (rows in split(which(eligible), diagnostics$section[left[eligible]])) {
        local_scale <- max(0.025, stats::quantile(abs(local_difference[rows]), 0.85, names = FALSE))
        adapted_scale <- max(0.025, stats::quantile(abs(adapted_difference[rows]), 0.85, names = FALSE))
        agrees <- local_difference[rows] * adapted_difference[rows] >= 0
        magnitude <- (abs(adapted_difference[rows]) +
                          abs(local_difference[rows]) * adapted_scale / local_scale) / 2
        score[rows] <- pmax(baseline_floor[rows], magnitude * ifelse(agrees, 1, 0.75))

        candidates <- rows[weak[rows]]
        if (!length(candidates)) next
        frozen_contrast <- abs(diagnostics$v3[right[candidates]] - diagnostics$v3[left[candidates]])
        cutoff <- max(0.05, min(0.15, stats::quantile(frozen_contrast, 0.85, names = FALSE)))
        budget <- sum(frozen_contrast >= cutoff)
        by_score <- order(
            -score[candidates],
            pmin(spots[left[candidates]], spots[right[candidates]]),
            pmax(spots[left[candidates]], spots[right[candidates]]),
            method = "radix"
        )
        called[candidates[utils::head(by_score, budget)]] <- TRUE
    }

    calibration <- calibrate_lineage_prior(diagnostics$v3, diagnostics$section, spots, anchor_counts)
    candidate <- tabulate(c(left[called], right[called]), length(spots)) > 0
    scope <- if (calibration_scope == "selective") candidate else pan_supported
    move <- scope & calibration$supported
    step <- rep(strength, sum(move))
    if (calibration_scope == "adaptive") {
        depth <- diagnostics$rna_pan_t_counts[move]
        step <- step * (depth / (depth + 1))
    }
    revised <- baseline
    revised[move] <- baseline[move] + step * (calibration$fraction[move] - baseline[move])
    updated <- abs(revised - baseline) > 1e-10
    revised[!updated] <- baseline[!updated]

    mass <- rowSums(weights[, target, drop = FALSE])
    output <- weights
    output[updated, target[2L]] <- revised[updated] * mass[updated]
    output[updated, target[1L]] <- mass[updated] - output[updated, target[2L]]

    diagnostics$anchor <- ifelse(calibration$supported, calibration$fraction, NA_real_)
    diagnostics$refined <- ifelse(mass > 0, revised, NA_real_)
    diagnostics$updated <- updated
    diagnostics$candidate <- diagnostics$boundary <- candidate
    diagnostics$anchor_supported <- calibration$supported
    if (calibration_scope != "selective") {
        diagnostics$calibration_step <- numeric(nrow(diagnostics))
        diagnostics$calibration_step[move] <- step
    }

    edges <- data.frame(
        left = spots[left],
        right = spots[right],
        weak = weak,
        eligible = eligible,
        score = score,
        called = called,
        initial_difference = initial,
        local_difference = local_difference,
        adapted_difference = adapted_difference,
        refined_difference = revised[right] - revised[left],
        stringsAsFactors = FALSE
    )
    result <- list(
        weights = output,
        diagnostics = diagnostics,
        edges = edges[called, , drop = FALSE],
        edge_scores = edges,
        target = target
    )
    if (!is.null(subtype_predictions)) {
        fine <- split_boundary_subtypes(result, subtype_predictions, subtype_method, candidate)
        result$diagnostics$subtype_scored <- candidate
        result$subtype_weights <- fine$weights
        result$dp_within_modeled_T <- fine$dp_within_modeled_T
        result$supported_subtypes <- fine$supported_subtypes
    }
    result
}

#' Selective boundary refinement wrapper for spacexr RCTD full-mode objects
#'
#' Convenience wrapper extracting weights, raw RNA counts, and spatial
#' coordinates from a fitted \code{spacexr} RCTD full-mode object and passing
#' them to \code{\link{refine_selective_boundaries}}. Use this wrapper with the
#' original GitHub \code{dmcable/spacexr} S4 class. For Bioconductor
#' \code{spacexr}, transpose the fitted weight assay into spots by types
#' and pass it with the query counts and coordinates to the matrix interface.
#'
#' @param fit A fitted \code{spacexr} \code{RCTD} object run in
#'   \code{RCTDmode = "full"}.
#' @param v3_predictions Optional data frame of RNA lineage estimates aligned by
#'   spot ID. Defaults to \code{NULL}, in which case \code{\link{predict_rna_priors}}
#'   computes frozen priors directly from the RCTD raw count matrix in pure R.
#' @param ... Additional arguments passed to
#'   \code{\link{refine_selective_boundaries}} (e.g., \code{anchor_counts},
#'   \code{subtype_predictions}, \code{target}, \code{radius}, \code{strength}).
#' @return The list returned by \code{\link{refine_selective_boundaries}}.
#' @export
refine_rctd_selective_boundaries <- function(fit, v3_predictions = NULL, ...) {
    if (!methods::is(fit, "RCTD") || !identical(fit@config$RCTDmode, "full")) {
        stop("Pass a fitted spacexr RCTD full-mode object.")
    }
    refine_selective_boundaries(
        weights = fit@results$weights,
        counts = fit@originalSpatialRNA@counts,
        coords = fit@originalSpatialRNA@coords,
        v3_predictions = v3_predictions,
        ...
    )
}
