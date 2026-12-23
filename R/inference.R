clamp_cor <- function(rho, eps = 1e-7) {
    pmin(pmax(rho, -1 + eps), 1 - eps)
}

#' Fisher-z variance for one correlation
#' @noRd
fisher_var <- function(rho, n, method) {
    if (n <= 3L) {
        return(rep(Inf, length(rho)))
    }
    if (identical(method, "spearman")) {
        # Bonett and Wright (2000) variance for Spearman correlations
        (1 + 0.5 * rho^2) / (n - 3)
    } else {
        # Pearson; also used as a working approximation for bicor
        rep(1 / (n - 3), length(rho))
    }
}

#' @title Fisher z-test of differential correlation
#' @description Tests \eqn{H_0: \rho_1 = \rho_2} for each gene pair with a
#' Fisher z transformation. Spearman uses the Bonett-Wright variance.
#' These p-values refer to observed sample correlations, not to the
#' bootstrap C/S/D ranking scores.
#' @param rho1,rho2 Numeric vectors of observed correlations.
#' @param n1,n2 Sample sizes.
#' @param method Correlation method used to obtain \code{rho1} and \code{rho2}.
#' @return A \code{data.frame} with columns \code{zDiff}, \code{pDiff}, and
#' \code{fdrDiff}.
#' @examples
#' fisher_diff_cor(0.8, 0.1, n1 = 40, n2 = 35, method = "spearman")
#' @export
fisher_diff_cor <- function(rho1, rho2, n1, n2, method = c("spearman", "pearson", "bicor")) {
    method <- match.arg(method)
    if (n1 <= 3L || n2 <= 3L) {
        stop("Fisher differential-correlation tests require more than 3 samples per condition")
    }
    r1 <- clamp_cor(rho1)
    r2 <- clamp_cor(rho2)
    z1 <- atanh(r1)
    z2 <- atanh(r2)
    se <- sqrt(fisher_var(r1, n1, method) + fisher_var(r2, n2, method))
    z_diff <- (z1 - z2) / se
    p <- 2 * stats::pnorm(-abs(z_diff))
    data.frame(
        zDiff = z_diff,
        pDiff = p,
        fdrDiff = stats::p.adjust(p, method = "BH"),
        stringsAsFactors = FALSE
    )
}

#' Observed correlation matrix for a chosen method
#' @noRd
observed_correlation <- function(x, method, nThreads) {
    compute_cor_matrix(x, method = method, nThreads = nThreads)
}

#' Attach observed correlations and Fisher tests to a CSD result
#' @noRd
add_differential_inference <- function(csd_df, x_1, x_2, method, nThreads) {
    obs_1 <- observed_correlation(x_1, method, nThreads)
    obs_2 <- observed_correlation(x_2, method, nThreads)
    n_genes <- ncol(obs_1)
    # Same pair order as summarizeResults: i > j, k from the fused loop
    n_pairs <- nrow(csd_df)
    rho_obs_1 <- numeric(n_pairs)
    rho_obs_2 <- numeric(n_pairs)
    k <- 1L
    for (i in 2:n_genes) {
        for (j in 1:(i - 1L)) {
            rho_obs_1[k] <- obs_1[i, j]
            rho_obs_2[k] <- obs_2[i, j]
            k <- k + 1L
        }
    }
    inf <- fisher_diff_cor(
        rho_obs_1, rho_obs_2,
        n1 = nrow(x_1), n2 = nrow(x_2), method = method
    )
    csd_df$rhoObs1 <- rho_obs_1
    csd_df$rhoObs2 <- rho_obs_2
    csd_df$zDiff <- inf$zDiff
    csd_df$pDiff <- inf$pDiff
    csd_df$fdrDiff <- inf$fdrDiff
    attr(csd_df, "n1") <- nrow(x_1)
    attr(csd_df, "n2") <- nrow(x_2)
    csd_df
}

#' @title Classify gene pairs by differential co-expression pattern
#' @description Assigns each pair a label using observed correlations, a
#' minimum effect size, and the Fisher differential-correlation FDR.
#' Labels:
#' \describe{
#' \item{C}{same-sign co-expression, both \eqn{|\rho|} at least
#' \code{min_abs_rho}, and no detected difference at \code{fdr}}
#' \item{S}{detected difference, one condition strong and the other weak}
#' \item{D}{detected difference, opposite signs, both conditions strong}
#' \item{changed}{detected difference that is neither S nor D}
#' \item{none}{no pattern meeting the thresholds}
#' }
#' Conserved (C) is the absence of a detected difference among strong
#' same-sign pairs, not a proof of equality.
#' @param csd_df Result of \code{\link{run_csd}} containing \code{rhoObs1},
#' \code{rhoObs2}, and \code{fdrDiff}.
#' @param fdr FDR cutoff for calling a correlation difference.
#' @param min_abs_rho Minimum absolute correlation for a "strong" edge.
#' @param weak_abs_rho Maximum absolute correlation for the weak side of an S
#' edge.
#' @param condition_names Names for condition 1 and condition 2.
#' @return \code{csd_df} with \code{label} and \code{stronger_in} columns.
#' @examples
#' set.seed(1)
#' x1 <- matrix(rnorm(80), 20, 4, dimnames = list(NULL, paste0("g", 1:4)))
#' x2 <- matrix(rnorm(60), 15, 4, dimnames = list(NULL, paste0("g", 1:4)))
#' x1[, 1] <- x1[, 2] + rnorm(20, sd = 0.1)
#' res <- run_csd(x1, x2, n_it = 10L, verbose = FALSE)
#' classify_csd_pairs(res, condition_names = c("case", "control"))
#' @export
classify_csd_pairs <- function(csd_df,
                               fdr = 0.05,
                               min_abs_rho = 0.3,
                               weak_abs_rho = 0.2,
                               condition_names = c("condition_1", "condition_2")) {
    needed <- c("rhoObs1", "rhoObs2", "fdrDiff", "rho1", "rho2")
    if (!all(needed %in% names(csd_df))) {
        stop("csd_df must contain rhoObs1, rhoObs2, fdrDiff, rho1 and rho2; run run_csd() first")
    }
    if (length(condition_names) != 2L) {
        stop("condition_names must have length 2")
    }
    r1 <- csd_df$rhoObs1
    r2 <- csd_df$rhoObs2
    strong1 <- abs(r1) >= min_abs_rho
    strong2 <- abs(r2) >= min_abs_rho
    weak1 <- abs(r1) <= weak_abs_rho
    weak2 <- abs(r2) <= weak_abs_rho
    same_sign <- sign(r1) == sign(r2) & r1 != 0 & r2 != 0
    opp_sign <- sign(r1) != sign(r2) & r1 != 0 & r2 != 0
    changed <- csd_df$fdrDiff <= fdr

    label <- rep("none", nrow(csd_df))
    is_s <- changed & ((strong1 & weak2) | (strong2 & weak1))
    is_d <- changed & opp_sign & strong1 & strong2
    is_c <- !changed & same_sign & strong1 & strong2
    is_changed <- changed & !is_s & !is_d

    label[is_c] <- "C"
    label[is_changed] <- "changed"
    label[is_s] <- "S"
    label[is_d] <- "D"

    stronger_in <- rep(NA_character_, nrow(csd_df))
    s_idx <- label == "S"
    if (any(s_idx)) {
        stronger_in[s_idx] <- ifelse(
            abs(r1[s_idx]) >= abs(r2[s_idx]),
            condition_names[[1]],
            condition_names[[2]]
        )
    }
    csd_df$label <- label
    csd_df$stronger_in <- stronger_in
    csd_df
}
