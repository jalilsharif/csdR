#' @title Permutation FDR for differential correlation
#' @description Estimates empirical p-values for \eqn{H_0: \rho_1 = \rho_2} by
#' pooling samples, permuting condition labels, and recomputing the Fisher
#' z statistic. Each pair's p-value uses that pair's own permutation null,
#' then Benjamini-Hochberg FDR is applied.
#'
#' This is slower than the analytic Fisher FDR already returned by
#' \code{\link{run_csd}}, and is intended for modest numbers of genes.
#' @param x_1,x_2 Expression matrices (samples x genes).
#' @param observed Optional \code{run_csd} result. Recomputed if \code{NULL}.
#' @param n_perm Number of label permutations.
#' @param method,covariates_1,covariates_2,nThreads Passed through to the
#' correlation calculation.
#' @param max_pairs Refuse to run when the number of gene pairs exceeds this
#' limit, unless raised by the user.
#' @param verbose Print progress.
#' @return \code{observed} with added columns \code{pPerm} and \code{fdrPerm}.
#' @examples
#' set.seed(1)
#' x1 <- matrix(rnorm(60), 15, 3, dimnames = list(NULL, paste0("g", 1:3)))
#' x2 <- matrix(rnorm(45), 15, 3, dimnames = list(NULL, paste0("g", 1:3)))
#' csd_permutation_fdr(x1, x2, n_perm = 9L, verbose = FALSE)
#' @export
csd_permutation_fdr <- function(x_1, x_2, observed = NULL,
                                n_perm = 100L,
                                method = c("spearman", "pearson", "bicor"),
                                covariates_1 = NULL,
                                covariates_2 = NULL,
                                nThreads = 1L,
                                max_pairs = 2e6,
                                verbose = TRUE) {
    method <- match.arg(method)
    validated <- validate_csd_input(x_1, x_2)
    x_1 <- validated$x_1
    x_2 <- validated$x_2
    genes <- validated$genes_to_analyze
    n_pairs <- length(genes) * (length(genes) - 1L) / 2L
    if (n_pairs > max_pairs) {
        stop(glue::glue(
            "Permutation FDR refused: {n_pairs} pairs exceeds max_pairs={max_pairs}. ",
            "Use the analytic fdrDiff from run_csd(), or raise max_pairs."
        ))
    }
    if (!is.null(covariates_1)) {
        x_1 <- residualize_expression(x_1, covariates_1)
    }
    if (!is.null(covariates_2)) {
        x_2 <- residualize_expression(x_2, covariates_2)
    }
    if (is.null(observed)) {
        dummy <- data.frame(
            Gene1 = character(n_pairs),
            Gene2 = character(n_pairs),
            stringsAsFactors = FALSE
        )
        observed <- add_differential_inference(
            dummy, x_1, x_2, method = method, nThreads = nThreads
        )
        # Fill gene names in the same pair order as run_csd()
        k <- 1L
        for (i in 2:length(genes)) {
            for (j in seq_len(i - 1L)) {
                observed$Gene1[k] <- genes[[j]]
                observed$Gene2[k] <- genes[[i]]
                k <- k + 1L
            }
        }
    }
    if (!all(c("zDiff", "rhoObs1") %in% names(observed))) {
        stop("observed must be a run_csd() result with Fisher columns")
    }

    n1 <- nrow(x_1)
    n2 <- nrow(x_2)
    pooled <- rbind(x_1, x_2)
    obs_stat <- abs(observed$zDiff)
    exceed <- integer(n_pairs)

    for (b in seq_len(n_perm)) {
        if (verbose && (b == 1L || b %% 10L == 0L || b == n_perm)) {
            log_progress(glue::glue("Permutation {b} of {n_perm}..."))
        }
        idx <- sample.int(n1 + n2)
        p1 <- pooled[idx[seq_len(n1)], , drop = FALSE]
        p2 <- pooled[idx[n1 + seq_len(n2)], , drop = FALSE]
        colnames(p1) <- genes
        colnames(p2) <- genes
        inf <- add_differential_inference(
            data.frame(Gene1 = observed$Gene1, Gene2 = observed$Gene2),
            p1, p2, method = method, nThreads = nThreads
        )
        exceed <- exceed + as.integer(abs(inf$zDiff) >= obs_stat)
    }

    observed$pPerm <- (1 + exceed) / (n_perm + 1)
    observed$fdrPerm <- stats::p.adjust(observed$pPerm, method = "BH")
    attr(observed, "permutation") <- list(n_perm = n_perm, method = method)
    observed
}
