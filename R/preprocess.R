#' @title Residualize expression against confounders
#' @description For each gene (column), regress expression on the supplied
#' sample-level covariates and keep the residuals. Use this before
#' co-expression analysis when batch, purity, or library size would otherwise
#' induce correlations.
#' @param x Numeric matrix, samples in rows and genes in columns.
#' @param covariates Numeric matrix or data.frame with the same number of rows
#' as \code{x}. Factors are expanded with \code{model.matrix}. An intercept is
#' always included.
#' @return Numeric matrix of residuals with the same dimensions and dimnames as
#' \code{x}.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(50), nrow = 10, ncol = 5)
#' colnames(x) <- paste0("g", 1:5)
#' batch <- rep(1:2, each = 5)
#' residualize_expression(x, covariates = data.frame(batch = factor(batch)))
#' @export
residualize_expression <- function(x, covariates) {
    if (is.null(covariates)) {
        return(x)
    }
    cov_df <- as.data.frame(covariates)
    if (nrow(cov_df) != nrow(x)) {
        stop("covariates must have the same number of rows as x (samples)")
    }
    design <- stats::model.matrix(~ ., data = cov_df)
    if (qr(design)$rank < ncol(design)) {
        stop("covariate design matrix is rank-deficient")
    }
    qr_design <- qr(design)
    resid_mat <- x - qr.fitted(qr_design, x)
    storage.mode(resid_mat) <- "double"
    dimnames(resid_mat) <- dimnames(x)
    resid_mat
}

#' Estimate Schäfer-Strimmer shrinkage intensity for a correlation matrix
#'
#' Implements the correlation-shrinkage intensity of Schäfer and Strimmer
#' (2005): lambda = sum_{i<j} Var(r_ij) / sum_{i<j} r_ij^2, truncated to
#' \eqn{[0, 1]}. Variances are estimated from the standardized observations.
#' @param x Numeric matrix, samples in rows.
#' @return List with \code{rho}, \code{var}, and \code{intensity}.
#' @noRd
schafer_strimmer_correlation <- function(x) {
    n <- nrow(x)
    p <- ncol(x)
    if (n < 4L) {
        stop("Schäfer-Strimmer shrinkage requires at least 4 samples")
    }
    xs <- scale(x, center = TRUE, scale = TRUE)
    if (any(!is.finite(xs))) {
        stop("Schäfer-Strimmer shrinkage requires non-constant genes")
    }
    rho <- crossprod(xs) / (n - 1)
    diag(rho) <- 1
    # Var(r_ij) estimated from products of standardized observations
    # (Schäfer & Strimmer 2005).
    var_rho <- matrix(0, p, p, dimnames = dimnames(rho))
    scale_factor <- n / ((n - 1)^3)
    for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
            w <- xs[, i] * xs[, j]
            v <- scale_factor * sum((w - mean(w))^2)
            var_rho[i, j] <- var_rho[j, i] <- v
        }
    }
    off <- upper.tri(rho, diag = FALSE)
    den <- sum(rho[off]^2)
    intensity <- if (den > 0) sum(var_rho[off]) / den else 1
    intensity <- max(0, min(1, intensity))
    list(rho = rho, var = var_rho, intensity = intensity)
}

#' @title Schäfer-Strimmer shrinkage of a correlation matrix
#' @description Shrinks off-diagonal correlations toward zero (identity target)
#' using the Schäfer-Strimmer (2005) intensity estimated from the data.
#' This is an estimator for the within-condition correlation matrix. It is not
#' used as a substitute for a differential-correlation test.
#' @param x Numeric matrix, samples in rows and genes in columns. Provide this
#' to estimate the intensity from the observations.
#' @param rho Optional precomputed correlation matrix. Used only when
#' \code{intensity} is supplied.
#' @param intensity Optional fixed intensity in \eqn{[0, 1]}. If \code{NULL}
#' and \code{x} is given, the Schäfer-Strimmer intensity is estimated from
#' \code{x}.
#' @return A list with \code{rho}, \code{intensity}, and, when estimated from
#' data, \code{var}.
#' @references Schäfer J. and Strimmer K. (2005). A shrinkage approach to
#' large-scale covariance matrix estimation and implications for functional
#' genomics. Statist. Appl. Genet. Mol. Biol. 4:32.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(80), 20, 4)
#' shrink_correlation(x)
#' @export
shrink_correlation <- function(x = NULL, rho = NULL, intensity = NULL) {
    if (is.null(intensity)) {
        if (is.null(x)) {
            stop("Provide x to estimate the Schäfer-Strimmer intensity, or supply intensity")
        }
        est <- schafer_strimmer_correlation(x)
        rho <- est$rho
        intensity <- est$intensity
        shrunk <- (1 - intensity) * rho
        diag(shrunk) <- 1
        return(list(rho = shrunk, intensity = intensity, var = est$var))
    }
    if (intensity < 0 || intensity > 1) {
        stop("intensity must be in [0, 1]")
    }
    if (is.null(rho)) {
        if (is.null(x)) {
            stop("Provide rho or x when intensity is supplied")
        }
        rho <- stats::cor(x)
    }
    if (!is.matrix(rho) || nrow(rho) != ncol(rho)) {
        stop("rho must be a square matrix")
    }
    shrunk <- (1 - intensity) * rho
    diag(shrunk) <- 1
    list(rho = shrunk, intensity = intensity)
}
