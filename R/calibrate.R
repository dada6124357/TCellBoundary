#' Within-section dual-anchor logit-intercept calibration
#'
#' Calibrates a section's \code{v3} CD8/(CD4 + CD8) prior using strict
#' co-expression (\code{core}) and continuous module-score (\code{soft})
#' within-section RNA anchor counts. For each rule with at least 20 total
#' anchors, shifts the prior log-odds by the difference between observed anchor
#' CD8 log-odds and anchor-weighted prior log-odds, then averages supported
#' rules.
#'
#' @param prior Numeric vector of spot-level \code{v3} CD8 fractions in
#'   \code{[0, 1]}.
#' @param section Vector of section identifiers aligned to \code{prior}.
#' @param spots Character vector of spot IDs aligned to \code{prior}.
#' @param anchor_counts Optional matrix or data frame with spot IDs as rownames
#'   and four nonnegative integer columns: \code{CD4_core}, \code{CD8_core},
#'   \code{CD4_soft}, and \code{CD8_soft}. When \code{NULL}, returns the
#'   unmodified prior with \code{supported = FALSE}.
#' @return A list with two elements:
#' \describe{
#'   \item{fraction}{Numeric vector of calibrated CD8 fractions.}
#'   \item{supported}{Logical vector indicating whether each spot belongs to a
#'     section with sufficient RNA anchor support (>= 20 anchors).}
#' }
#' @export
calibrate_lineage_prior <- function(prior, section, spots, anchor_counts = NULL) {
    proposal <- prior
    supported <- rep(FALSE, length(prior))
    if (is.null(anchor_counts)) {
        return(list(fraction = proposal, supported = supported))
    }

    raw <- as.matrix(anchor_counts)
    required <- c("CD4_core", "CD8_core", "CD4_soft", "CD8_soft")
    if (!boundary_has_names(rownames(raw)) || !all(spots %in% rownames(raw)) ||
        !all(required %in% colnames(raw))) {
        stop("Align the four RNA anchor count columns (CD4_core, CD8_core, CD4_soft, CD8_soft) by spot ID.")
    }
    counts <- raw[spots, required, drop = FALSE]
    if (!is.numeric(counts) || any(!is.finite(counts) | counts < 0 | counts != floor(counts))) {
        stop("Supply nonnegative integer RNA anchor counts.")
    }
    clip <- function(x) pmin(0.99, pmax(0.01, x))
    for (rows in split(seq_along(prior), section)) {
        logits <- stats::qlogis(clip(prior[rows]))
        estimates <- lapply(c("core", "soft"), function(rule) {
            cd4 <- counts[rows, paste0("CD4_", rule)]
            cd8 <- counts[rows, paste0("CD8_", rule)]
            total <- cd4 + cd8
            if (sum(total) < 20) return(NULL)
            observed <- (sum(cd8) + 0.5) / (sum(total) + 1)
            expected <- stats::weighted.mean(prior[rows], total)
            shift <- stats::qlogis(observed) - stats::qlogis(clip(expected))
            stats::plogis(logits + shift)
        })
        estimates <- Filter(Negate(is.null), estimates)
        if (length(estimates)) {
            proposal[rows] <- rowMeans(do.call(cbind, estimates))
            supported[rows] <- TRUE
        }
    }
    list(fraction = proposal, supported = supported)
}
