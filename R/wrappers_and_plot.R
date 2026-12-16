#' Refine CD4/CD8 boundaries directly from a Seurat spatial object
#'
#' Convenience wrapper that extracts raw RNA counts and tissue coordinates from
#' a \code{Seurat} spatial object and calls
#' \code{\link{refine_selective_boundaries}}. Supports both Seurat v4 and v5.
#'
#' @param object A \code{Seurat} object containing spatial transcriptomics data.
#' @param weights Numeric matrix (spots x cell types) of upstream deconvolution
#'   weights aligned to cells/spots in \code{object}.
#' @param assay Optional assay name (defaults to
#'   \code{Seurat::DefaultAssay(object)}).
#' @param layer Count layer/slot name. Defaults to \code{"counts"}.
#' @param image Optional spatial image name passed to
#'   \code{Seurat::GetTissueCoordinates()}.
#' @param ... Additional arguments forwarded to
#'   \code{\link{refine_selective_boundaries}} (e.g., \code{v3_predictions},
#'   \code{anchor_counts}, \code{target}, \code{strength}).
#' @return The list returned by \code{\link{refine_selective_boundaries}}.
#' @export
refine_seurat_boundaries <- function(object, weights, assay = NULL,
                                     layer = "counts", image = NULL, ...) {
    if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Install the 'Seurat' package to use refine_seurat_boundaries().")
    }
    if (is.null(assay)) {
        assay <- Seurat::DefaultAssay(object)
    }
    counts <- tryCatch(
        Seurat::GetAssayData(object, assay = assay, layer = layer),
        error = function(e) Seurat::GetAssayData(object, assay = assay, slot = layer)
    )
    raw_coords <- if (is.null(image)) {
        Seurat::GetTissueCoordinates(object)
    } else {
        Seurat::GetTissueCoordinates(object, image = image)
    }
    raw_coords <- as.data.frame(raw_coords)
    axes <- if (all(c("x", "y") %in% names(raw_coords))) c("x", "y") else
        c("imagecol", "imagerow")
    if (!all(axes %in% names(raw_coords)) ||
        !all(vapply(raw_coords[axes], is.numeric, logical(1)))) {
        stop("Supply Seurat spatial coordinates with x/y or imagecol/imagerow columns.")
    }
    spots <- if ("cell" %in% names(raw_coords)) as.character(raw_coords$cell) else
        rownames(raw_coords)
    if (!boundary_has_names(spots)) stop("Seurat spatial coordinates require unique spot IDs.")
    coords <- data.frame(
        x = raw_coords[[axes[1L]]],
        y = raw_coords[[axes[2L]]],
        row.names = spots,
        stringsAsFactors = FALSE
    )
    common <- intersect(rownames(weights), intersect(rownames(coords), colnames(counts)))
    if (length(common) < 2L) {
        stop("Fewer than 2 overlapping spot IDs across weights, counts, and Seurat coordinates.")
    }
    refine_selective_boundaries(
        weights = weights[common, , drop = FALSE],
        counts = counts[, common, drop = FALSE],
        coords = coords[common, , drop = FALSE],
        ...
    )
}


#' Refine CD4/CD8 boundaries directly from a SpatialExperiment object
#'
#' Convenience wrapper that extracts raw RNA counts and spatial coordinates from
#' a Bioconductor \code{SpatialExperiment} object and calls
#' \code{\link{refine_selective_boundaries}}.
#'
#' @param spe A \code{SpatialExperiment} object.
#' @param weights Numeric matrix (spots x cell types) of upstream deconvolution
#'   weights aligned to columns of \code{spe}.
#' @param assay_name Name of the count assay in \code{spe}. Defaults to
#'   \code{"counts"}.
#' @param ... Additional arguments forwarded to
#'   \code{\link{refine_selective_boundaries}}.
#' @return The list returned by \code{\link{refine_selective_boundaries}}.
#' @export
refine_spe_boundaries <- function(spe, weights, assay_name = "counts", ...) {
    if (!requireNamespace("SpatialExperiment", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        stop("Install 'SpatialExperiment' and 'SummarizedExperiment' to use refine_spe_boundaries().")
    }
    counts <- SummarizedExperiment::assay(spe, assay_name)
    sc <- SpatialExperiment::spatialCoords(spe)
    coords <- data.frame(
        x = as.numeric(sc[, 1L]),
        y = as.numeric(sc[, 2L]),
        row.names = colnames(spe),
        stringsAsFactors = FALSE
    )
    common <- intersect(rownames(weights), intersect(rownames(coords), colnames(counts)))
    if (length(common) < 2L) {
        stop("Fewer than 2 overlapping spot IDs across weights and SpatialExperiment.")
    }
    refine_selective_boundaries(
        weights = weights[common, , drop = FALSE],
        counts = counts[, common, drop = FALSE],
        coords = coords[common, , drop = FALSE],
        ...
    )
}


#' Visualize refined T-cell proportions and called weak boundaries
#'
#' Produces a publication-ready spatial summary plot from the output of
#' \code{\link{refine_selective_boundaries}} using base R graphics (no extra
#' plotting dependencies required).
#'
#' @param res Result list returned by \code{\link{refine_selective_boundaries}}.
#' @param panel Character string selecting the view: \code{"overview"} (default
#'   3-panel layout: upstream, refined, and called weak boundaries),
#'   \code{"comparison"} (upstream vs refined), \code{"shift"} (spot-level
#'   proportion shift in percentage points), or \code{"edges"} (called weak
#'   boundaries overlaid on spots).
#' @param section Optional section ID to plot when \code{res$diagnostics} spans
#'   multiple sections. Defaults to the first section.
#' @param point_size Numeric character expansion (\code{cex}) for spots.
#'   Defaults to \code{1.1}.
#' @param edge_col Color for called weak-edge boundary segments. Defaults to
#'   \code{"#B83B28"}.
#' @return Invisibly returns \code{res}.
#' @examples
#' data(tcell_boundary_example)
#' res <- refine_selective_boundaries(
#'     weights = tcell_boundary_example$weights,
#'     counts = tcell_boundary_example$counts,
#'     coords = tcell_boundary_example$coords,
#'     anchor_counts = tcell_boundary_example$anchor_counts
#' )
#' plot_tcell_boundaries(res)
#' @export
plot_tcell_boundaries <- function(res, panel = c("overview", "comparison", "shift", "edges"),
                                  section = NULL, point_size = 1.1, edge_col = "#B83B28") {
    panel <- match.arg(panel)
    diag <- res$diagnostics
    if (is.null(diag) || !all(c("x", "y", "baseline", "refined") %in% colnames(diag))) {
        stop("res must be a result list returned by refine_selective_boundaries().")
    }
    if ("section" %in% colnames(diag)) {
        if (is.null(section)) {
            section <- unique(diag$section)[1L]
        }
        diag <- diag[diag$section == section, , drop = FALSE]
    }
    spots <- rownames(diag)
    pal_frac <- grDevices::colorRampPalette(c("#162B49", "#2F6690", "#6FA394", "#E5C168"))(100L)
    pal_div <- grDevices::colorRampPalette(c("#1A5683", "#F4F6F8", "#B83B28"))(100L)

    map_col <- function(vals, pal, lim) {
        idx <- rep(NA_integer_, length(vals))
        ok <- is.finite(vals)
        scaled <- (pmin(pmax(vals[ok], lim[1L]), lim[2L]) - lim[1L]) / max(lim[2L] - lim[1L], 1e-12)
        idx[ok] <- pmin(pmax(as.integer(round(scaled * (length(pal) - 1L))) + 1L, 1L), length(pal))
        out <- rep("#E2E8F0", length(vals))
        out[ok] <- pal[idx[ok]]
        out
    }

    draw_spots <- function(vals, title, pal, lim) {
        graphics::plot(
            diag$x, diag$y,
            col = map_col(vals, pal, lim),
            pch = 16, cex = point_size, asp = 1,
            xlab = "", ylab = "", xaxt = "n", yaxt = "n",
            main = title, bty = "o", fg = "#CBD5E1"
        )
    }

    draw_edges <- function() {
        draw_spots(diag$refined, sprintf("Called weak boundaries (n = %d)", nrow(edges_sub)),
                   grDevices::colorRampPalette(c("#E8ECEF", "#94A3B8"))(100L), c(0, 1))
        if (nrow(edges_sub) > 0L) {
            graphics::segments(
                x0 = diag[edges_sub$left, "x"],
                y0 = diag[edges_sub$left, "y"],
                x1 = diag[edges_sub$right, "x"],
                y1 = diag[edges_sub$right, "y"],
                col = edge_col, lwd = 2.0
            )
        }
    }

    edges <- res$edges
    if (!is.null(edges) && nrow(edges) > 0L) {
        edges_sub <- edges[edges$left %in% spots & edges$right %in% spots, , drop = FALSE]
    } else {
        edges_sub <- data.frame(left = character(), right = character())
    }

    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)

    if (panel == "overview") {
        graphics::par(mfrow = c(1, 3), mar = c(1.2, 1.2, 2.5, 1.0))
        draw_spots(diag$baseline, "Upstream CD8/(CD4+CD8)", pal_frac, c(0, 1))
        draw_spots(diag$refined, "Refined CD8/(CD4+CD8)", pal_frac, c(0, 1))
        draw_edges()
    } else if (panel == "comparison") {
        graphics::par(mfrow = c(1, 2), mar = c(1.2, 1.2, 2.5, 1.0))
        draw_spots(diag$baseline, "Upstream CD8/(CD4+CD8)", pal_frac, c(0, 1))
        draw_spots(diag$refined, "Refined CD8/(CD4+CD8)", pal_frac, c(0, 1))
    } else if (panel == "shift") {
        graphics::par(mfrow = c(1, 1), mar = c(1.5, 1.5, 2.5, 1.5))
        shift_pp <- 100 * (diag$refined - diag$baseline)
        lim <- max(10, max(abs(shift_pp), na.rm = TRUE))
        draw_spots(shift_pp, "Refinement shift (pp)", pal_div, c(-lim, lim))
    } else {
        graphics::par(mfrow = c(1, 1), mar = c(1.5, 1.5, 2.5, 1.5))
        draw_edges()
    }
    invisible(res)
}
