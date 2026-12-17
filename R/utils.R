#' Check that a character vector has unique non-empty names
#'
#' @param x Character vector to validate.
#' @return Logical scalar.
#' @keywords internal
boundary_has_names <- function(x) {
    length(x) > 0L && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
}

#' Build within-section spatial neighbor edges
#'
#' Computes undirected neighbor spot pairs within each tissue section using
#' the union of directed eight-nearest-neighbor lists truncated at the radius.
#' On irregular layouts, additional in-radius neighbors can be omitted.
#'
#' @param coords Numeric matrix of spatial coordinates with two columns
#'   (\code{x}, \code{y}).
#' @param section Vector of section identifiers aligned to rows of
#'   \code{coords}.
#' @param radius Optional positive numeric distance cutoff in coordinate units.
#'   When \code{NULL}, defaults to \code{1.43 * median(nearest_neighbor_dist)}
#'   per section.
#' @return Two-column integer matrix of 1-based row indices (\code{left},
#'   \code{right}) with \code{left < right}.
#' @export
boundary_edges <- function(coords, section, radius = NULL) {
    blocks <- split(seq_len(nrow(coords)), section)
    pairs <- lapply(blocks, function(index) {
        if (length(index) < 2L) return(matrix(integer(), 0L, 2L))
        xy <- coords[index, , drop = FALSE]
        nearest <- RANN::nn2(xy, k = min(9L, nrow(xy)))
        if (any(nearest$nn.dists[, 2L] == 0)) {
            stop("Coincident coordinates within a section.")
        }
        limit <- if (is.null(radius)) 1.43 * stats::median(nearest$nn.dists[, 2L]) else radius
        use <- which(nearest$nn.dists > 0 & nearest$nn.dists <= limit, arr.ind = TRUE)
        i <- index[use[, 1L]]
        j <- index[nearest$nn.idx[use]]
        unique(cbind(pmin(i, j), pmax(i, j)))
    })
    do.call(rbind, unname(pairs))
}

#' Contrast-gated Gaussian smoothing of a lineage prior on eligible edges
#'
#' Smooths a spot-level CD8/(CD4 + CD8) prior vector across eligible neighbor
#' edges using Gaussian affinity weights \code{exp(-((z_j - z_i) / 0.15)^2)}
#' and returns a half-step update preserving sharp transitions.
#'
#' @param prior Numeric vector of spot-level lineage fractions in \code{[0, 1]}.
#' @param left Integer vector of left endpoint indices for eligible edges.
#' @param right Integer vector of right endpoint indices for eligible edges.
#' @return Numeric vector of smoothed lineage fractions.
#' @export
pool_boundary_prior <- function(prior, left, right) {
    if (!length(left)) return(prior)
    contrast <- prior[right] - prior[left]
    affinity <- exp(-(contrast / 0.15)^2)
    graph <- Matrix::sparseMatrix(
        i = c(left, right),
        j = c(right, left),
        x = rep(affinity, 2L),
        dims = rep(length(prior), 2L)
    )
    pooled <- (prior + drop(graph %*% prior)) / (1 + Matrix::rowSums(graph))
    (prior + pooled) / 2
}

#' Compute domain-adapted v3 CD8 lineage proposal
#'
#' Combines local (\code{v2_gated}) and cross-cohort variance-reference
#' (\code{variance_reference}) estimates using continuous source-distance and
#' inter-model agreement weights, with optional augmented-model blending.
#'
#' @param predictions Data frame aligned to fitted spots containing either
#'   \code{source_distance}, \code{v2_gated}, and \code{variance_reference}, or
#'   a precomputed \code{domain_CD8_proposal} / \code{v3} column.
#' @return Numeric vector of domain-adapted CD8 proportions in \code{[0, 1]}.
#' @export
section_v3_proposal <- function(predictions) {
    components <- c("source_distance", "v2_gated", "variance_reference")
    if (!all(components %in% names(predictions))) {
        proposal <- predictions[["domain_CD8_proposal"]]
        if (is.null(proposal)) return(predictions[["v3"]])
        if (!is.numeric(proposal) || any(!is.finite(proposal) | proposal < 0 | proposal > 1)) {
            stop("Supply finite domain-adapted CD8 fractions between zero and one.")
        }
        return(proposal)
    }
    distance <- predictions$source_distance
    local <- predictions$v2_gated
    reference <- predictions$variance_reference
    if (any(!is.finite(distance) | !is.finite(local) | !is.finite(reference) |
            local < 0 | local > 1 | reference < 0 | reference > 1)) {
        stop("Invalid v3 component predictions.")
    }
    agreement <- 1 / (1 + ((local - reference) / 0.35)^2)
    source_weight <- stats::plogis((distance - 0.34) / 0.045) * (0.5 + 0.5 * agreement)
    prior <- (1 - source_weight) * local + source_weight * reference
    if (!all(c("augmented_CD8", "augmented_weight") %in% names(predictions))) {
        return(prior)
    }
    extra <- predictions$augmented_CD8
    weight <- predictions$augmented_weight
    if (any(!is.finite(extra) | extra < 0 | extra > 1 |
            !is.finite(weight) | weight < 0 | weight > 1)) {
        stop("Supply finite augmented CD8 fractions and mixture weights between zero and one.")
    }
    (1 - weight) * prior + weight * extra
}

#' Validate and align upstream weights, coordinates, and RNA predictions
#'
#' @keywords internal
align_boundary_inputs <- function(weights, coords, predictions, target, section, radius, strength) {
    weights <- as.matrix(weights)
    spots <- rownames(weights)
    if (!boundary_has_names(spots) || !length(spots) ||
        !boundary_has_names(colnames(weights)) || !is.numeric(weights) ||
        any(!is.finite(weights) | weights < 0) || any(!is.finite(rowSums(weights)))) {
        stop("Supply finite nonnegative weights with unique spot and type names.")
    }
    if (length(target) != 2L || !boundary_has_names(target) || !all(target %in% colnames(weights))) {
        stop("Name the fitted CD4 and CD8 types, in that order.")
    }
    if (!is.null(radius) &&
        (!is.numeric(radius) || length(radius) != 1L || !is.finite(radius) || radius <= 0)) {
        stop("radius must be one positive distance in coordinate units.")
    }
    if (!is.numeric(strength) || length(strength) != 1L ||
        !is.finite(strength) || strength < 0 || strength > 1) {
        stop("strength must be between zero and one.")
    }
    coords <- as.data.frame(coords)
    predictions <- as.data.frame(predictions)
    if (!boundary_has_names(rownames(coords)) || !boundary_has_names(rownames(predictions)) ||
        !all(spots %in% rownames(coords)) || !all(spots %in% rownames(predictions))) {
        stop("Supply coordinates and v3 predictions aligned by fitted spot ID.")
    }
    if (!all(c("x", "y") %in% names(coords))) {
        stop("Supply coordinates with x and y columns.")
    }
    if (is.null(section)) section <- rep("section", nrow(coords))
    if (!is.null(names(section))) section <- section[rownames(coords)]
    if (length(section) != nrow(coords) || anyNA(section) || any(!nzchar(section))) {
        stop("Section IDs must match the coordinates.")
    }
    section <- section[match(spots, rownames(coords))]
    xy <- as.matrix(coords[spots, c("x", "y")])
    if (!is.numeric(xy) || any(!is.finite(xy))) {
        stop("Supply finite numeric coordinates.")
    }
    predictions <- predictions[spots, , drop = FALSE]
    if (all(c("x", "y") %in% names(predictions)) &&
        !isTRUE(all.equal(xy, as.matrix(predictions[, c("x", "y")]), tolerance = 1e-10))) {
        stop("Prediction coordinates differ from the fitted coordinates.")
    }
    total <- rowSums(weights)
    mass <- rowSums(weights[, target, drop = FALSE])
    pair <- mass / pmax(total, .Machine$double.xmin)
    baseline <- ifelse(mass > 0, weights[, target[2L]] / mass, 0.5)
    v3 <- predictions[["v3"]]
    pan <- predictions[["rna_pan_t_counts"]]
    if (!is.numeric(v3) || any(!is.finite(v3) | v3 < 0 | v3 > 1) ||
        !is.numeric(pan) || any(!is.finite(pan) | pan < 0)) {
        stop("Supply finite v3 CD8 proportions in [0, 1] and nonnegative pan-T RNA counts.")
    }
    data.frame(
        row.names = spots,
        x = xy[, 1L],
        y = xy[, 2L],
        section = section,
        pair_mass = pair,
        baseline = ifelse(mass > 0, baseline, NA_real_),
        refined = ifelse(mass > 0, baseline, NA_real_),
        v3 = v3,
        rna_pan_t_counts = pan,
        candidate = rep(FALSE, length(spots)),
        boundary = rep(FALSE, length(spots)),
        updated = rep(FALSE, length(spots)),
        stringsAsFactors = FALSE
    )
}
