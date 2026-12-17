#' Load built-in frozen RNA lineage priors
#'
#' Loads the frozen 164-gene dual-branch RNA lineage prior bundle bundled with
#' \pkg{TCellBoundary}, containing the local/adaptive \code{v2_gated} ensembles,
#' cross-domain \code{variance_reference} model, Hellinger isotonic transfer
#' curve, and augmented cross-cohort Ridge transfer heads.
#'
#' @return A named list containing the frozen dual-branch RNA prior parameters.
#' @export
load_frozen_rna_priors <- function() {
    path <- system.file("extdata", "frozen_rna_priors.rds", package = "TCellBoundary")
    if (!nzchar(path) || !file.exists(path)) {
        stop("Bundled frozen_rna_priors.rds not found in TCellBoundary installation.")
    }
    readRDS(path)
}


#' @keywords internal
priors_grid_edges <- function(xy, core_idx) {
    if (is.null(xy)) {
        return(list(i = integer(0), j = integer(0), dist2 = numeric(0)))
    }
    n <- nrow(xy)
    blocks <- split(seq_len(n), core_idx)
    parts <- lapply(blocks, function(idx) {
        if (length(idx) < 2L) return(NULL)
        cxy <- xy[idx, , drop = FALSE]
        nn <- RANN::nn2(cxy, k = min(9L, nrow(cxy)))
        d1 <- nn$nn.dists[, 2L]
        if (any(d1 == 0)) {
            stop("Coincident coordinates within a section.")
        }
        med_d <- stats::median(d1)
        scale_xy <- if (med_d > 1.5) med_d else 1.0
        sxy <- cxy / scale_xy
        limit <- sqrt(2.0) + 0.01
        d_scaled <- nn$nn.dists / scale_xy
        use <- which(d_scaled > 0 & d_scaled <= limit, arr.ind = TRUE)
        if (!nrow(use)) return(NULL)
        a <- idx[use[, 1L]]
        b <- idx[nn$nn.idx[use]]
        keep <- a < b
        if (!any(keep)) return(NULL)
        a <- a[keep]
        b <- b[keep]
        # Deduplicate undirected pairs
        ord <- order(a, b)
        a <- a[ord]
        b <- b[ord]
        dup <- c(FALSE, a[-1L] == a[-length(a)] & b[-1L] == b[-length(b)])
        a <- a[!dup]
        b <- b[!dup]
        d2 <- (xy[a, 1L] - xy[b, 1L])^2 + (xy[a, 2L] - xy[b, 2L])^2
        d2 <- d2 / (scale_xy^2)
        list(i = a, j = b, dist2 = d2)
    })
    parts <- Filter(Negate(is.null), parts)
    if (!length(parts)) {
        return(list(i = integer(0), j = integer(0), dist2 = numeric(0)))
    }
    list(
        i = unlist(lapply(parts, `[[`, "i"), use.names = FALSE),
        j = unlist(lapply(parts, `[[`, "j"), use.names = FALSE),
        dist2 = unlist(lapply(parts, `[[`, "dist2"), use.names = FALSE)
    )
}


#' @keywords internal
priors_mean_by_core <- function(mat, core_idx, n_cores) {
    sums <- rowsum(mat, core_idx, reorder = TRUE)
    cnts <- as.numeric(tabulate(core_idx, nbins = n_cores))
    sums / pmax(cnts, 1.0)
}


#' @keywords internal
priors_fit_mixture <- function(y, signature, steps = 55L) {
    eps <- 1e-10
    capture <- rowSums(signature)
    profiles <- signature / pmax(capture, eps)
    t_profiles <- t(profiles)
    k <- nrow(signature)
    n <- nrow(y)
    fractions <- matrix(1.0 / k, nrow = n, ncol = k)
    for (st in seq_len(steps)) {
        expected <- fractions %*% profiles
        assigned <- fractions * ((y / pmax(expected, eps)) %*% t_profiles)
        fractions <- assigned + 0.3
        fractions <- fractions / pmax(rowSums(fractions), eps)
    }
    out <- sweep(fractions, 2L, capture, "/")
    out / pmax(rowSums(out), eps)
}


#' @keywords internal
priors_row_norm_graph <- function(n, i, j, weights) {
    if (!length(i)) {
        return(Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(n, n)))
    }
    aff <- Matrix::sparseMatrix(
        i = c(i, j),
        j = c(j, i),
        x = c(weights, weights),
        dims = c(n, n)
    )
    mass <- Matrix::rowSums(aff)
    inv_m <- 1.0 / pmax(mass, 1e-12)
    Matrix::Diagonal(x = inv_m) %*% aff
}


#' @keywords internal
priors_base_edge_weights <- function(counts, i, j, contrasts) {
    if (!length(i)) return(numeric(0))
    n_c <- length(contrasts)
    diffs <- matrix(0.0, nrow = length(i), ncol = n_c)
    for (k in seq_len(n_c)) {
        a <- rowSums(counts[, contrasts[[k]]$pos, drop = FALSE])
        b <- rowSums(counts[, contrasts[[k]]$neg, drop = FALSE])
        p <- (a + 1.0) / (a + b + 2.0)
        v <- p * (1.0 - p) / (a + b + 3.0)
        diffs[, k] <- (p[i] - p[j])^2 / (v[i] + v[j] + 0.02^2)
    }
    m_lin <- min(3L, n_c)
    if (m_lin == 3L) {
        d1 <- diffs[, 1L]; d2 <- diffs[, 2L]; d3 <- diffs[, 3L]
        lineage <- d1 + d2 + d3 - pmin(d1, d2, d3) - pmax(d1, d2, d3)
    } else if (m_lin == 2L) {
        lineage <- 0.5 * (diffs[, 1L] + diffs[, 2L])
    } else {
        lineage <- diffs[, 1L]
    }
    barrier <- lineage
    if (n_c > 3L) {
        for (k in 4L:n_c) {
            barrier <- pmax(barrier, diffs[, k])
        }
    }
    1.0 / (1.0 + pmax(0.0, barrier - 1.0))
}


#' @keywords internal
priors_entmax15 <- function(logits) {
    shifted <- logits - apply(logits, 1L, max)
    scaled <- shifted * 0.5
    lower <- apply(scaled, 1L, min) - 1.0
    upper <- apply(scaled, 1L, max)
    for (iter in seq_len(28L)) {
        thr <- 0.5 * (lower + upper)
        mass <- pmax(scaled - thr, 0.0)^2
        too_much <- rowSums(mass) > 1.0
        lower <- ifelse(too_much, thr, lower)
        upper <- ifelse(too_much, upper, thr)
    }
    w <- pmax(scaled - upper, 0.0)^2
    w / pmax(rowSums(w), 1e-12)
}


#' @keywords internal
priors_marker_evidence <- function(counts, marker_idx, panel_mat) {
    ref4 <- as.numeric(panel_mat[marker_idx, "CD4"])
    ref8 <- as.numeric(panel_mat[marker_idx, "CD8"])
    ref_mass <- ref4 + ref8
    pseudo <- max(as.numeric(stats::quantile(ref_mass, 0.25, names = FALSE)) * 0.05, 1e-8)
    log_ratio <- log((ref8 + pseudo) / (ref4 + pseudo))
    rel <- sqrt(ref_mass / max(as.numeric(stats::quantile(ref_mass, 0.9, names = FALSE)), pseudo))
    signed_w <- pmin(pmax(log_ratio, -4.0), 4.0) * pmin(pmax(rel, 0.0), 1.0)
    scale_w <- max(sum(abs(signed_w)), 1e-8)

    local_cnt <- counts[, marker_idx, drop = FALSE]
    depth <- pmax(rowSums(counts), 1.0)
    log_rate <- log1p(10000.0 * (local_cnt / depth))
    local_det <- local_cnt / (local_cnt + 1.0)
    eff_w <- sweep(sqrt(local_det), 2L, abs(signed_w), "*")
    local_norm <- pmax(rowSums(eff_w), 1e-8)
    sgn_w <- sign(signed_w)
    score <- rowSums(sweep(log_rate * eff_w, 2L, sgn_w, "*")) / local_norm
    support <- pmin(pmax(rowSums(eff_w) / scale_w, 0.0), 1.0)
    prob <- stats::plogis(pmin(pmax(score / 0.45, -30.0), 30.0))
    amb <- exp(-abs(score) / 0.45)
    list(score = score, prob = prob, support = support, amb = amb)
}


#' @keywords internal
priors_v2_edge_weights <- function(counts, i, j, contrasts, marker_idx, panel_mat) {
    ev <- priors_marker_evidence(counts, marker_idx, panel_mat)
    if (!length(i)) {
        return(list(w = numeric(0), ev = ev))
    }
    base_gate <- priors_base_edge_weights(counts, i, j, contrasts)
    edge_ev <- abs(ev$prob[i] - ev$prob[j]) * sqrt(ev$support[i] * ev$support[j])
    boundary_gate <- 1.0 / (1.0 + (edge_ev / 0.28)^2)

    depth <- pmax(rowSums(counts), 1.0)
    expr <- log1p(10000.0 * (counts / depth))
    nrm <- sqrt(rowSums(expr^2))
    unit <- expr / pmax(nrm, 1e-12)
    sim <- rowSums(unit[i, , drop = FALSE] * unit[j, , drop = FALSE])
    sim <- pmin(pmax((sim + 1.0) * 0.5, 0.0), 1.0)
    sim_gate <- 0.25 + 0.75 * sim
    amb_edge <- sqrt(ev$amb[i] * ev$amb[j])
    sim_gate <- 1.0 - amb_edge * (1.0 - sim_gate)
    list(w = base_gate * boundary_gate * sim_gate, ev = ev)
}


#' @keywords internal
priors_eval_hgb_head <- function(head, X, core_idx, n_cores, query_profiles) {
    n <- nrow(X)
    base_pred <- rep.int(head$baseline, n)
    is_leaf <- head$is_leaf
    val <- head$value
    feat <- head$feat
    thresh <- head$thresh
    miss_left <- head$miss_left
    left <- head$left
    right <- head$right

    for (rt in head$tree_roots) {
        node <- rep.int(rt, n)
        active <- seq_len(n)
        while (length(active) > 0L) {
            nd <- node[active]
            lf <- is_leaf[nd]
            if (any(lf)) {
                done <- active[lf]
                base_pred[done] <- base_pred[done] + val[nd[lf]]
                active <- active[!lf]
                if (!length(active)) break
                nd <- node[active]
            }
            xv <- X[active + (feat[nd] - 1L) * n]
            go_l <- ifelse(is.na(xv), miss_left[nd], xv <= thresh[nd])
            node[active] <- ifelse(go_l, left[nd], right[nd])
        }
    }

    z <- sweep(X, 2L, head$center, "-")
    z <- sweep(z, 2L, head$scale, "/")
    z <- pmin(pmax(z, -4.0), 4.0)
    local_lin <- as.numeric(z %*% head$coef)
    gap <- local_lin - base_pred
    gap_sum <- as.numeric(rowsum(gap, core_idx, reorder = TRUE))
    gap_cnt <- as.numeric(tabulate(core_idx, nbins = n_cores))
    gap_mean <- gap_sum / pmax(gap_cnt, 1.0)
    p <- pmin(pmax(base_pred + 0.5 * (gap - gap_mean[core_idx]), 0.0), 1.0)

    # Nearest-2 Hellinger distance per core
    ref_prof <- head$profiles
    k_take <- min(2L, nrow(ref_prof))
    nearest <- numeric(n_cores)
    for (c_id in seq_len(n_cores)) {
        diffs <- sweep(ref_prof, 2L, query_profiles[c_id, ], "-")
        d_vec <- sqrt(rowSums(diffs^2)) / sqrt(2.0)
        nearest[c_id] <- mean(sort(d_vec)[seq_len(k_take)])
    }
    list(p = p, dist = nearest[core_idx])
}


#' @keywords internal
priors_combine_heads <- function(heads, X, core_idx, n_cores, query_profiles) {
    n_h <- length(heads)
    n <- nrow(X)
    p_mat <- matrix(0.0, nrow = n, ncol = n_h)
    w_mat <- matrix(0.0, nrow = n, ncol = n_h)
    for (k in seq_len(n_h)) {
        res <- priors_eval_hgb_head(heads[[k]], X, core_idx, n_cores, query_profiles)
        p_mat[, k] <- res$p
        w_mat[, k] <- pmax(res$dist, 0.025)^(-4.0)
    }
    w_mat <- w_mat / rowSums(w_mat)
    p_comb <- rowSums(w_mat * p_mat)
    sd_comb <- sqrt(rowSums(w_mat * (p_mat - p_comb)^2))
    list(p = p_comb, sd = sd_comb)
}


#' @keywords internal
priors_closest_source <- function(query_profiles, bank_profiles, studies) {
    uniq_s <- sort(unique(studies))
    n_cores <- nrow(query_profiles)
    by_s <- matrix(0.0, nrow = n_cores, ncol = length(uniq_s))
    for (c_id in seq_len(n_cores)) {
        diffs <- sweep(bank_profiles, 2L, query_profiles[c_id, ], "-")
        d_all <- sqrt(rowSums(diffs^2)) / sqrt(2.0)
        for (si in seq_along(uniq_s)) {
            d_sub <- sort(d_all[studies == uniq_s[si]])
            by_s[c_id, si] <- mean(d_sub[seq_len(min(2L, length(d_sub)))])
        }
    }
    apply(by_s, 1L, min)
}


#' @keywords internal
priors_variance_reference <- function(counts, edges, core_idx, n_cores, contrasts, anchor) {
    n <- nrow(counts)
    n_g <- ncol(counts)
    depth <- rowSums(counts)
    bulk <- rowsum(counts, core_idx, reorder = TRUE)
    prior <- (bulk + 0.5) / (rowSums(bulk) + 0.5 * n_g)
    rate <- (counts + prior[core_idx, , drop = FALSE]) / (depth + 1.0)
    variance <- rate * (1.0 - rate) / (depth + 2.0)

    i <- edges$i
    j <- edges$j
    if (length(i) > 0L) {
        dist_w <- 1.0 / pmax(edges$dist2, 1e-12)
        n_c <- length(contrasts)
        cmat <- matrix(0.0, nrow = length(i), ncol = n_c)
        for (k in seq_len(n_c)) {
            pos_c <- rowSums(counts[, contrasts[[k]]$pos, drop = FALSE])
            neg_c <- rowSums(counts[, contrasts[[k]]$neg, drop = FALSE])
            p_c <- (pos_c + 1.0) / (pos_c + neg_c + 2.0)
            v_c <- p_c * (1.0 - p_c) / (pos_c + neg_c + 3.0)
            cmat[, k] <- (p_c[i] - p_c[j])^2 / (v_c[i] + v_c[j] + 0.02^2)
        }
        d1 <- cmat[, 1L]; d2 <- cmat[, 2L]; d3 <- cmat[, 3L]
        lineage <- d1 + d2 + d3 - pmin(d1, d2, d3) - pmax(d1, d2, d3)
        context <- pmax(cmat[, 4L], cmat[, 5L])
        barrier <- pmax(lineage, context)
        conduct <- 1.0 / (1.0 + pmax(barrier - 1.0, 0.0))

        src <- c(i, j)
        dst <- c(j, i)
        has_dst <- depth[dst] > 0

        make_trans <- function(ew) {
            w2 <- c(ew, ew) * has_dst
            mat <- Matrix::sparseMatrix(i = src, j = dst, x = w2, dims = c(n, n))
            deg <- Matrix::rowSums(mat)
            list(T = Matrix::Diagonal(x = 1.0 / pmax(deg, 1e-14)) %*% mat, deg = deg)
        }

        nb <- make_trans(dist_w * conduct)
        ug <- make_trans(dist_w)
        nearby <- nb$T
        mass <- nb$deg
        capacity <- ug$deg

        mean_r <- as.matrix(nearby %*% rate)
        nearby_sq <- nearby
        nearby_sq@x <- nearby_sq@x^2
        var_mean <- as.matrix(nearby_sq %*% variance)
        hetero <- pmax(as.matrix(nearby %*% (rate^2 - variance)) - mean_r^2 + var_mean, 0.0)
        sq_bias <- pmax((rate - mean_r)^2 - variance - var_mean, 0.0)
        w_var <- variance / pmax(variance + var_mean + hetero + sq_bias, 1e-20)
        ratio_mc <- ifelse(capacity > 0, mass / capacity, 0.0)
        w_var <- w_var * ratio_mc
        adaptive <- rate + w_var * (mean_r - rate)
    } else {
        adaptive <- rate
    }

    norm_rows <- function(m) {
        m <- pmax(m, 0.0)
        m / pmax(rowSums(m), 1e-20)
    }
    v_local <- norm_rows(rate)
    v_adapt <- norm_rows(adaptive)

    sig <- anchor$signature
    i4 <- match("CD4", anchor$types)
    i8 <- match("CD8", anchor$types)

    encode_cv <- function(rates_m, exposure) {
        exp_c <- pmax(exposure, 1.0)
        scaled <- rates_m * exp_c
        abund <- priors_fit_mixture(scaled, sig, steps = 55L)
        r4 <- abund[, i4]
        r8 <- abund[, i8]
        ratio <- r8 / pmax(r4 + r8, 1e-12)
        bal <- matrix(0.0, nrow = nrow(rates_m), ncol = length(contrasts))
        for (k in seq_len(length(contrasts))) {
            a <- rowSums(scaled[, contrasts[[k]]$pos, drop = FALSE])
            b <- rowSums(scaled[, contrasts[[k]]$neg, drop = FALSE])
            bal[, k] <- log((a + 0.5) / (b + 0.5))
        }
        cbind(log1p(1000.0 * rates_m), bal, abund, ratio)
    }

    core_mass <- as.numeric(rowsum(depth, core_idx, reorder = TRUE))
    core_cnt <- as.numeric(tabulate(core_idx, nbins = n_cores))
    core_depth <- core_mass / pmax(core_cnt, 1.0)
    core_rate <- bulk / pmax(core_mass, 1.0)
    reg_small <- encode_cv(core_rate, core_depth)
    regional <- reg_small[core_idx, , drop = FALSE]
    loc_enc <- encode_cv(v_local, depth)
    adp_enc <- encode_cv(v_adapt, depth)
    X <- cbind(loc_enc, regional, adp_enc - loc_enc)

    # estimate(X, anchor)
    z <- sweep(X, 2L, anchor$mean, "-")
    z <- sweep(z, 2L, anchor$scale, "/")
    z <- pmin(pmax(z, -4.0), 4.0)
    p_est <- pmin(pmax(as.numeric(sweep(z, 2L, anchor$center, "-") %*% anchor$coef) + anchor$bias, 0.0), 1.0)

    # reference_blend(X, anchor)
    width <- ncol(X) %/% 3L
    reg_cols <- (width + 1L):(width + n_g)
    dist_reg <- abs(sweep(sweep(X[, reg_cols, drop = FALSE], 2L, anchor$mean[reg_cols], "-"),
                          2L, anchor$scale[reg_cols], "/"))
    outside <- rowMeans(dist_reg > 3.0)
    sup_w <- 1.0 / (1.0 + (outside / 0.10)^2)
    ref_ratio <- pmin(pmax(X[, width] + X[, ncol(X)], 0.0), 1.0)
    orig <- sup_w * p_est + (1.0 - sup_w) * ref_ratio

    # within-core residual
    diff_rp <- ref_ratio - p_est
    diff_sum <- as.numeric(rowsum(diff_rp, core_idx, reorder = TRUE))
    diff_mean <- diff_sum / pmax(core_cnt, 1.0)
    dev <- diff_rp - diff_mean[core_idx]
    pmin(pmax(orig + sup_w * anchor$gradient_gain * dev, 0.0), 1.0)
}


#' Predict full dual-branch local and domain-adapted RNA CD8 lineage priors in pure R
#'
#' Computes spot-level local (\code{v2_gated}), cross-domain
#' (\code{variance_reference}), isotonic-fused (\code{v3}), and augmented
#' Ridge transfer (\code{augmented_CD8}, \code{augmented_weight}) CD8/(CD4 + CD8)
#' RNA lineage estimates plus pan-T RNA counts directly from a raw gene-by-spot
#' count matrix and spatial coordinates using the frozen dual-branch priors
#' bundled in \pkg{TCellBoundary}. Requires no Python installation.
#'
#' @param counts Numeric or sparse (\code{Matrix}) raw RNA count matrix with
#'   gene symbols as rownames and spot IDs as colnames.
#' @param coords Optional data frame or matrix of spatial coordinates aligned by
#'   spot ID (columns \code{x} and \code{y}, optional \code{core_id}). Supplying
#'   \code{coords} enables the full spatial dual-branch \code{v2_gated} and
#'   \code{variance_reference} estimators matching the paper benchmark.
#' @param section Optional section IDs in count-column order, or a vector named
#'   by spot ID. If omitted, uses \code{coords$core_id} when available and
#'   otherwise treats all spots as one section.
#' @param priors Optional preloaded prior list from
#'   \code{\link{load_frozen_rna_priors}}.
#' @return A data frame with spot IDs as rownames and columns \code{v3},
#'   \code{v2_gated}, \code{variance_reference}, \code{source_distance},
#'   \code{reference_weight}, \code{augmented_CD8}, \code{ensemble_sd},
#'   \code{augmented_weight}, and \code{rna_pan_t_counts}, ready to pass to
#'   \code{\link{refine_selective_boundaries}}. The \code{panel_coverage}
#'   attribute reports matched and total panel sizes and missing symbols.
#' @examples
#' data(tcell_boundary_example)
#' priors_df <- predict_rna_priors(
#'     counts = tcell_boundary_example$counts,
#'     coords = tcell_boundary_example$coords
#' )
#' head(priors_df)
#' @importFrom Matrix colSums rowSums sparseMatrix Diagonal
#' @export
predict_rna_priors <- function(counts, coords = NULL, section = NULL, priors = NULL) {
    if (is.null(counts)) {
        stop("Supply a raw gene-by-spot count matrix to predict_rna_priors().")
    }
    if (is.null(priors)) {
        priors <- load_frozen_rna_priors()
    }
    spots <- colnames(counts)
    if (!boundary_has_names(spots)) {
        stop("counts must have unique non-empty column names (spot IDs).")
    }
    gene_names <- rownames(counts)
    if (is.null(gene_names)) {
        stop("counts must have gene symbols as rownames.")
    }

    n_spots <- length(spots)
    coords_df <- if (!is.null(coords)) as.data.frame(coords) else NULL
    if (is.null(section)) {
        if (!is.null(coords_df) && "core_id" %in% colnames(coords_df)) {
            sec_vec <- as.character(coords_df[spots, "core_id"])
        } else {
            sec_vec <- rep("section", n_spots)
        }
    } else {
        if (!is.null(names(section))) {
            if (!boundary_has_names(names(section))) stop("Use unique spot IDs to name section.")
            section <- section[spots]
        }
        sec_vec <- as.character(section)
    }
    if (length(sec_vec) != n_spots || anyNA(sec_vec) || any(!nzchar(sec_vec))) {
        stop("Supply a section ID for every count column.")
    }

    xy <- NULL
    if (!is.null(coords_df) && all(c("x", "y") %in% colnames(coords_df))) {
        if (!all(spots %in% rownames(coords_df))) {
            stop("coords must contain coordinates for every spot column in counts.")
        }
        xy <- as.matrix(coords_df[spots, c("x", "y"), drop = FALSE])
        storage.mode(xy) <- "double"
    }

    # Align counts to the 164 frozen panel genes (exact match, then case-insensitive)
    panel_genes <- priors$genes
    n_genes <- length(panel_genes)
    idx <- match(panel_genes, gene_names)
    miss <- is.na(idx)
    if (any(miss)) {
        upper_in <- toupper(gene_names)
        idx[miss] <- match(toupper(panel_genes[miss]), upper_in)
    }
    aligned <- matrix(0.0, nrow = n_spots, ncol = n_genes)
    present <- which(!is.na(idx))
    if (length(present) > 0L) {
        sub_mat <- counts[idx[present], , drop = FALSE]
        aligned[, present] <- t(as.matrix(sub_mat))
    }
    if (any(!is.finite(aligned)) || any(aligned < 0)) {
        stop("Panel RNA counts must be finite and nonnegative. Supply raw counts.")
    }
    markers <- c("CD4", "CD8A", "CD8B")
    missing_markers <- intersect(markers, panel_genes[is.na(idx)])
    if (length(missing_markers)) {
        warning("Missing lineage markers: ", paste(missing_markers, collapse = ", "),
                ". Panel coverage: ", length(present), "/", n_genes, " genes.")
    }

    # Pan-T RNA counts (case-insensitive across full input matrix)
    pan_genes <- c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2", "CD247")
    pan_idx <- which(toupper(gene_names) %in% pan_genes)
    if (length(pan_idx) > 0L) {
        pan_counts <- as.numeric(Matrix::colSums(counts[pan_idx, , drop = FALSE]))
    } else {
        pan_counts <- rep(0.0, n_spots)
    }

    # Sort spots lexically to match Python v1/v2 deterministic ordering, then map back
    ord <- order(spots)
    inv_ord <- order(ord)
    c_ord <- aligned[ord, , drop = FALSE]
    sec_ord <- sec_vec[ord]
    xy_ord <- if (!is.null(xy)) xy[ord, , drop = FALSE] else NULL

    core_levels <- sort(unique(sec_ord))
    core_idx <- match(sec_ord, core_levels)
    n_cores <- length(core_levels)

    # Predefined boundary markers and contrasts (matching rna_neighbor.py / count_variance.py)
    markers <- c("CD8B", "CD8A", "CD4", "CD40LG", "IL7R", "ICOS", "CCL5", "GZMK",
                 "CD3D", "CD3E", "CD3G", "CD2", "NKG7", "PRF1", "CD19", "MS4A1",
                 "CD79A", "CD14", "CD163", "TYROBP", "PDCD1", "CTLA4")
    marker_idx <- match(markers, panel_genes)
    marker_idx <- marker_idx[!is.na(marker_idx)]

    contrast_defs <- list(
        list(pos = c("CD8B"), neg = c("CD40LG")),
        list(pos = c("CD8A"), neg = c("CD4")),
        list(pos = c("CCL5", "GZMK"), neg = c("IL7R", "ICOS")),
        list(pos = c("CD3D", "CD3E", "CD2"), neg = c("CD19", "CD79A", "MS4A1")),
        list(pos = c("CD3D", "CD3E", "CD2"), neg = c("CD14", "TYROBP", "CD163"))
    )
    contrasts <- lapply(contrast_defs, function(cd) {
        list(
            pos = match(cd$pos, panel_genes),
            neg = match(cd$neg, panel_genes)
        )
    })

    edges <- priors_grid_edges(xy_ord, core_idx)
    dist_w <- if (length(edges$i) > 0L) 1.0 / pmax(edges$dist2, 1e-12) else numeric(0)

    # Core bulk profile for v1/v2 Hellinger distance
    bulk_mean <- priors_mean_by_core(c_ord, core_idx, n_cores)
    rate_core <- (bulk_mean + 0.02) / (rowSums(bulk_mean) + 0.02 * n_genes)
    query_profiles <- sqrt(rate_core)

    depth <- rowSums(c_ord)
    panel_mat <- priors$panel_matrix
    profile_t <- t(panel_mat) # 11 x 164
    sub_cd4 <- match("CD4", colnames(panel_mat))
    sub_cd8 <- match("CD8", colnames(panel_mat))

    # --- Branch 1A: v1 local features (402 cols, 100% deterministic) ---
    embed_v1 <- function(mat) {
        tot <- rowSums(mat)
        rates <- log1p(1000.0 * (mat + rate_core[core_idx, , drop = FALSE]) / (tot + 1.0))
        abund <- priors_fit_mixture(mat, profile_t, steps = 55L)
        bal <- matrix(0.0, nrow = nrow(mat), ncol = length(contrasts))
        for (k in seq_len(length(contrasts))) {
            a <- rowSums(mat[, contrasts[[k]]$pos, drop = FALSE])
            b <- rowSums(mat[, contrasts[[k]]$neg, drop = FALSE])
            bal[, k] <- log((0.5 + a) / (0.5 + b))
        }
        r8 <- abund[, sub_cd8] / pmax(abund[, sub_cd4] + abund[, sub_cd8], 1e-12)
        cbind(rates, bal, abund, r8)
    }

    loc_v1 <- embed_v1(c_ord)
    reg_v1 <- priors_mean_by_core(loc_v1, core_idx, n_cores)[core_idx, , drop = FALSE]
    cols_v1 <- c(marker_idx, (n_genes + 1L):ncol(loc_v1))
    shared_v1 <- cbind(loc_v1, reg_v1[, cols_v1, drop = FALSE], log1p(depth))
    X_local <- cbind(shared_v1, matrix(0.0, nrow = n_spots, ncol = ncol(loc_v1)))
    res_local <- priors_combine_heads(priors$heads_local, X_local, core_idx, n_cores, query_profiles)
    local_p <- res_local$p

    # --- Branch 1B: v2 adaptive features (414 cols) & ambiguity gating -> v2_gated ---
    ev_final <- priors_marker_evidence(c_ord, marker_idx, panel_mat)
    amb_vec <- ev_final$amb

    # Compute held-out molecule split adaptive view (saving/restoring caller RNG state)
    old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
        if (old_seed_exists) {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    }, add = TRUE)
    set.seed(41209L)

    smooth_v2 <- function(tr_mat) {
        if (!length(edges$i)) {
            return(list(tr_mat, tr_mat, tr_mat))
        }
        ew <- priors_v2_edge_weights(tr_mat, edges$i, edges$j, contrasts, marker_idx, panel_mat)$w
        gated <- priors_row_norm_graph(n_spots, edges$i, edges$j, dist_w * ew)
        nb1 <- as.matrix(gated %*% tr_mat)
        nb2 <- as.matrix(gated %*% nb1)
        list(tr_mat, tr_mat + nb1, tr_mat + nb1 + nb2)
    }

    int_cnt <- pmax(round(c_ord), 0.0)
    half1 <- matrix(stats::rbinom(length(int_cnt), size = as.integer(int_cnt), prob = priors$split_fraction),
                    nrow = n_spots, ncol = n_genes)
    half2 <- int_cnt - half1
    splits <- list(half1, half2)
    loss <- matrix(0.0, nrow = n_spots, ncol = 3L)
    for (k_sp in 1L:2L) {
        tr <- splits[[k_sp]]
        ho <- splits[[3L - k_sp]][, marker_idx, drop = FALSE]
        pr_cnt <- priors_mean_by_core(tr[, marker_idx, drop = FALSE], core_idx, n_cores) + 0.02
        pr_prob <- (pr_cnt / rowSums(pr_cnt))[core_idx, , drop = FALSE]
        sm_list <- smooth_v2(tr)
        for (sc in 1L:3L) {
            restr <- sm_list[[sc]][, marker_idx, drop = FALSE] + 2.0 * pr_prob
            prob_m <- restr / rowSums(restr)
            loss[, sc] <- loss[, sc] - rowSums(ho * log(pmax(prob_m, 1e-12)))
        }
    }
    w_scale <- priors_entmax15(-(loss - apply(loss, 1L, min)) / 2.0)
    eq_depth <- function(m) {
        m / pmax(rowSums(m), 1.0) * pmax(depth, 1.0)
    }
    sm_full <- smooth_v2(c_ord)
    adaptive_cnt <- w_scale[, 1L] * eq_depth(sm_full[[1L]]) +
                    w_scale[, 2L] * eq_depth(sm_full[[2L]]) +
                    w_scale[, 3L] * eq_depth(sm_full[[3L]])

    embed_v2 <- function(mat, pre_v1 = NULL, pre_ev = NULL) {
        b1 <- if (is.null(pre_v1)) embed_v1(mat) else pre_v1
        ev <- if (is.null(pre_ev)) priors_marker_evidence(mat, marker_idx, panel_mat) else pre_ev
        cbind(b1, ev$score, ev$prob, ev$support, ev$amb)
    }

    loc_v2 <- embed_v2(c_ord, pre_v1 = loc_v1, pre_ev = ev_final)
    adp_v2 <- embed_v2(adaptive_cnt)
    reg_v2 <- priors_mean_by_core(loc_v2, core_idx, n_cores)[core_idx, , drop = FALSE]
    cols_v2 <- c(marker_idx, (n_genes + 1L):ncol(loc_v2))
    shared_v2 <- cbind(reg_v2[, cols_v2, drop = FALSE], loc_v2, log1p(depth))
    X_adapt <- cbind(shared_v2, adp_v2 - loc_v2)
    full_p <- priors_combine_heads(priors$heads_adaptive, X_adapt, core_idx, n_cores, query_profiles)$p

    # Per-core ambiguity quantile cutoff (q = 0.95)
    cutoff_vec <- numeric(n_spots)
    for (c_id in seq_len(n_cores)) {
        pos <- which(core_idx == c_id)
        cutoff_vec[pos] <- as.numeric(stats::quantile(amb_vec[pos], probs = priors$ambiguity_quantile, names = FALSE))
    }
    str_a <- priors$adaptive_strength
    v2_gated_ord <- ifelse(amb_vec >= cutoff_vec, (1.0 - str_a) * local_p + str_a * full_p, local_p)

    # --- Branch 2: Cross-domain variance_reference (543 cols, 100% deterministic) ---
    var_ref_ord <- priors_variance_reference(c_ord, edges, core_idx, n_cores, contrasts, priors$anchor)

    # --- Stage 0: Isotonic transfer fusion -> v3 ---
    src_dist_core <- priors_closest_source(query_profiles, priors$v3_profiles, priors$v3_studies)
    src_dist_ord <- src_dist_core[core_idx]
    ref_weight_ord <- stats::approx(priors$iso_x, priors$iso_y, xout = src_dist_ord, rule = 2)$y
    v3_ord <- pmin(pmax((1.0 - ref_weight_ord) * v2_gated_ord + ref_weight_ord * var_ref_ord, 0.0), 1.0)

    # --- Branch 3: Augmented Ridge transfer head (rna_boundary_transfer.py) ---
    aug_cd8_ord <- numeric(n_spots)
    aug_sd_ord <- numeric(n_spots)
    aug_w_ord <- numeric(n_spots)
    head_coefs <- priors$head_coefs
    head_ints <- priors$head_intercepts
    head_names <- priors$head_names
    bank_profiles <- priors$bank_profiles
    bank_studies <- priors$bank_studies

    for (c_id in seq_len(n_cores)) {
        pos <- which(core_idx == c_id)
        local_c <- c_ord[pos, , drop = FALSE]
        r_sums <- rowSums(local_c)
        obs <- local_c / pmax(r_sums, 1.0)
        det <- colMeans(local_c > 0)
        obs_mean <- colMeans(obs)
        obs_var <- colMeans((sweep(obs, 2L, obs_mean, "-"))^2)
        mean_depth <- max(mean(r_sums), 1.0)
        ex_var <- pmax(obs_var - obs_mean / mean_depth, 0.0)
        v_wt <- sqrt(ex_var / pmax(obs_var, 1e-20))
        rel <- sqrt(det / (det + 0.02)) * (0.5 + 0.5 * v_wt)
        x_aug <- sweep(log1p(1000.0 * obs), 2L, rel, "*")

        b_sum <- colSums(local_c)
        b_sqrt <- sqrt(b_sum / max(sum(b_sum), 1.0))
        diffs <- sweep(bank_profiles, 2L, b_sqrt, "-")
        dists <- sqrt(rowSums(diffs^2)) / sqrt(2.0)
        source_d <- vapply(head_names, function(nm) {
            d_sub <- sort(dists[bank_studies == nm])
            mean(d_sub[seq_len(min(2L, length(d_sub)))])
        }, numeric(1))
        z_sm <- -source_d / 0.10
        z_sm <- z_sm - max(z_sm)
        w_sm <- exp(z_sm) / sum(exp(z_sm))

        lin_p <- sweep(tcrossprod(x_aug, head_coefs), 2L, head_ints, "+")
        parts <- stats::plogis(lin_p)
        est <- as.numeric(parts %*% w_sm)
        spr <- sqrt(as.numeric(((parts - est)^2) %*% w_sm))
        gate <- exp(-4.0 * min(dists)^2) / (1.0 + (spr / 0.18)^2)
        gate <- gate * r_sums / (r_sums + 30.0)

        aug_cd8_ord[pos] <- pmin(pmax(est, 0.0), 1.0)
        aug_sd_ord[pos] <- spr
        aug_w_ord[pos] <- 0.5 * gate
    }

    # Restore original spot order
    result <- data.frame(
        v3 = v3_ord[inv_ord],
        v2_gated = v2_gated_ord[inv_ord],
        variance_reference = var_ref_ord[inv_ord],
        source_distance = src_dist_ord[inv_ord],
        reference_weight = ref_weight_ord[inv_ord],
        augmented_CD8 = aug_cd8_ord[inv_ord],
        ensemble_sd = aug_sd_ord[inv_ord],
        augmented_weight = aug_w_ord[inv_ord],
        rna_pan_t_counts = pan_counts,
        row.names = spots,
        stringsAsFactors = FALSE
    )
    attr(result, "panel_coverage") <- list(matched = length(present), total = n_genes,
                                           missing = panel_genes[is.na(idx)])
    result
}
