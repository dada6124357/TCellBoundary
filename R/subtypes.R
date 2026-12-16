#' Conditionally allocate refined CD4 and CD8 weights into fine T-cell subtypes
#'
#' Multiplies refined coarse CD4 and CD8 lineage weights at selected boundary
#' spots by conditional within-lineage subtype shares (e.g., from a spatially
#' cross-validated TabNet head), preserving each parent lineage weight sum.
#'
#' @param coarse Result list returned by \code{\link{refine_selective_boundaries}}
#'   containing \code{weights}, \code{diagnostics}, and \code{target}.
#' @param subtype_predictions Data frame aligned by spot ID containing
#'   conditional within-lineage subtype share columns suffixed by
#'   \code{paste0("_", method)}.
#' @param method Character string naming the subtype estimator suffix; one of
#'   \code{"exchange"}, \code{"no_exchange"}, \code{"profile"},
#'   \code{"tabnet_no_exchange"}, \code{"tabnet_ranking"}, or
#'   \code{"mlp_ranking"}.
#' @param selected Logical vector indicating which spots receive subtype
#'   allocation. Defaults to \code{coarse$diagnostics$updated}.
#' @return A list with:
#' \describe{
#'   \item{weights}{Numeric matrix of subtype weights for selected spots.}
#'   \item{dp_within_modeled_T}{Named numeric vector of double-positive (DP)
#'     thymocyte scores within modeled T cells, or \code{NA} when unavailable.}
#'   \item{supported_subtypes}{Character vector of enabled fine subtype names.}
#' }
#' @export
split_boundary_subtypes <- function(coarse, subtype_predictions, method = "exchange",
                                    selected = coarse$diagnostics$updated) {
    method <- match.arg(method, c("exchange", "no_exchange", "profile",
                                  "tabnet_no_exchange", "tabnet_ranking", "mlp_ranking"))
    subtype_predictions <- as.data.frame(subtype_predictions)
    spots <- rownames(coarse$diagnostics)
    if (!boundary_has_names(rownames(subtype_predictions)) ||
        !all(spots %in% rownames(subtype_predictions))) {
        stop("Align the subtype predictions by spot ID.")
    }
    predictions <- subtype_predictions[spots, , drop = FALSE]
    if (all(c("x", "y") %in% names(predictions)) &&
        !isTRUE(all.equal(as.matrix(coarse$diagnostics[, c("x", "y")]),
                          as.matrix(predictions[, c("x", "y")]), tolerance = 1e-10))) {
        stop("Subtype prediction coordinates differ from the coarse fit.")
    }
    lineages <- list(
        c("CD4_unresolved", "naive_CD4", "Treg", "Tfh", "Th1"),
        c("CD8_unresolved", "naive_CD8", "effector_CD8", "TRM_CD8")
    )
    split_parts <- lapply(seq_along(lineages), function(k) {
        names_k <- lineages[[k]]
        labels <- paste0(names_k, "_", method)
        present <- labels %in% colnames(predictions)
        available <- present
        available[present] <- colSums(!is.na(predictions[, labels[present], drop = FALSE])) > 0
        if (!available[1L]) {
            stop("Supply the unresolved class for each lineage.")
        }
        shares <- as.matrix(predictions[, labels[available], drop = FALSE])
        if (!is.numeric(shares) || any(!is.finite(shares) | shares < 0 | shares > 1) ||
            any(abs(rowSums(shares) - 1) > 1e-6)) {
            stop("Conditional subtype shares must be finite and sum to one within each lineage.")
        }
        colnames(shares) <- names_k[available]
        amount <- coarse$weights[selected, coarse$target[k]]
        (shares[selected, , drop = FALSE] / rowSums(shares)[selected]) * amount
    })
    double_positive <- predictions[[paste0("DP_thymocyte_", method)]]
    if (is.null(double_positive) || all(is.na(double_positive))) {
        double_positive <- rep(NA_real_, nrow(predictions))
    } else if (!is.numeric(double_positive) ||
               any(!is.finite(double_positive) | double_positive < 0 | double_positive > 1)) {
        stop("Supply finite double-positive scores or leave the class unavailable.")
    }
    list(
        weights = do.call(cbind, split_parts),
        dp_within_modeled_T = stats::setNames(double_positive[selected], spots[selected]),
        supported_subtypes = unlist(lapply(split_parts, function(m) colnames(m)[-1L]), use.names = FALSE)
    )
}
