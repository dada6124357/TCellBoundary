#' Simulated spatial lymphoid grid example for TCellBoundary
#'
#' A compact 12 x 12 spatial grid (144 spots) representing a lymphoid tissue
#' section with a sharp vertical CD4/CD8 T-cell boundary that is flattened in
#' the upstream deconvolution weights (\code{|delta| < 0.25}), together with
#' matching raw pan-T RNA counts, local and domain-adapted RNA proposals,
#' within-section RNA anchor counts, and conditional subtype shares.
#'
#' @format A named list with six components:
#' \describe{
#'   \item{weights}{Numeric matrix (144 x 4) of upstream deconvolution weights
#'     for \code{CD4}, \code{CD8}, \code{B_cell}, and \code{Myeloid}.}
#'   \item{counts}{Sparse gene-by-spot RNA count matrix (\code{dgCMatrix}) for
#'     pan-T and lineage marker genes.}
#'   \item{coords}{Data frame (144 x 3) with columns \code{x}, \code{y}, and
#'     \code{core_id}.}
#'   \item{v3_predictions}{Data frame (144 x 5) with columns \code{v3},
#'     \code{v2_gated}, \code{source_distance}, \code{variance_reference}, and
#'     \code{rna_pan_t_counts}.}
#'   \item{anchor_counts}{Integer matrix (144 x 4) with columns
#'     \code{CD4_core}, \code{CD8_core}, \code{CD4_soft}, and \code{CD8_soft}.}
#'   \item{subtype_predictions}{Data frame (144 x 6) of conditional
#'     within-lineage subtype shares (\code{_exchange} suffix).}
#' }
#' @usage data(tcell_boundary_example)
#' @examples
#' data(tcell_boundary_example)
#' str(tcell_boundary_example, max.level = 1)
"tcell_boundary_example"
