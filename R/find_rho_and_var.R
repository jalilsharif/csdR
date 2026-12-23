#' Compute pairwise correlations with optional robust / rank methods
#' @noRd
compute_cor_matrix <- function(x, method = c("spearman", "pearson", "bicor"),
                               nThreads = 1L) {
    method <- match.arg(method)
    if (method == "spearman") {
        ranks <- matrixStats::colRanks(x, ties.method = "average",
                                       preserveShape = TRUE)
        return(WGCNA::cor(ranks, nThreads = nThreads))
    }
    if (method == "pearson") {
        return(WGCNA::cor(x, nThreads = nThreads))
    }
    WGCNA::bicor(x, nThreads = nThreads, quick = 0, pearsonFallback = "none")
}

log_progress <- function(msg) {
    message(glue::glue("{date()} => {msg}"))
}

#' @title Run bootstrapping of correlations within a dataset
#' @description Low-level bootstrap of pairwise correlations within one
#' condition. Prefer \code{\link{run_csd}} for a two-condition analysis.
#' @importFrom RhpcBLASctl blas_set_num_threads
#' @importFrom glue glue
#' @importFrom WGCNA cor bicor
#' @importFrom matrixStats colRanks
#' @param x Numeric matrix, genes in columns, samples in rows.
#' @param method Correlation method: \code{"spearman"} (default),
#' \code{"pearson"}, or \code{"bicor"}.
#' @param covariates Optional sample-level covariates residualized out before
#' correlation; see \code{\link{residualize_expression}}.
#' @inheritParams run_csd
#' @return A list with \code{rho} (bootstrap mean correlations) and
#' \code{var} (bootstrap variances).
#' @examples
#' data("normal_expression")
#' cor_res <- run_cor_bootstrap(
#'     x = normal_expression[, 1:20],
#'     n_it = 20, nThreads = 1L, verbose = FALSE
#' )
#' @export
run_cor_bootstrap <- function(x, n_it = 20L, nThreads = 1L,
                              verbose = TRUE, iterations_gap = 1L,
                              method = c("spearman", "pearson", "bicor"),
                              covariates = NULL) {
    method <- match.arg(method)
    blas_set_num_threads(nThreads)
    if (!is.null(covariates)) {
        if (verbose) {
            log_progress("Residualizing expression against covariates...")
        }
        x <- residualize_expression(x, covariates)
    }
    n_res <- ncol(x)
    gene_names <- colnames(x)
    rho_matrix <- array(0, c(n_res, n_res),
        dimnames = list(gene_names, gene_names)
    )
    var_matrix <- array(0, c(n_res, n_res),
        dimnames = list(gene_names, gene_names)
    )
    for (i in seq_len(n_it)) {
        if (verbose && i %% iterations_gap == 0) {
            log_progress(glue("Running bootstrap iteration {i} of {n_it}..."))
        }
        bootstrap_ind <- sample(seq_len(nrow(x)), replace = TRUE)
        cor_matrix <- compute_cor_matrix(x[bootstrap_ind, , drop = FALSE],
                                         method = method, nThreads = nThreads)
        welford_update(
            mu = rho_matrix, var = var_matrix,
            cor_matrix = cor_matrix,
            iteration = i, n_threads = nThreads
        )
    }
    if (n_it < 2L) {
        stop("n_it must be at least 2 to estimate a bootstrap variance")
    }
    var_matrix <- var_matrix / (n_it - 1)
    list(rho = rho_matrix, var = var_matrix, method = method)
}

validate_csd_input <- function(x_1, x_2) {
    if (anyNA(x_1)) {
        stop("Argument x_1 has missing values")
    }
    if (anyNA(x_2)) {
        stop("Argument x_2 has missing values")
    }
    if (is.null(colnames(x_1)) || is.null(colnames(x_2))) {
        stop("The input matrices must be labelled with gene names")
    }
    genes_to_analyze <- intersect(colnames(x_1), colnames(x_2))
    if (length(genes_to_analyze) < 2L) {
        stop("Need at least two shared gene names")
    }
    if (length(genes_to_analyze) != ncol(x_1)) {
        warning(glue("{ncol(x_1)-length(genes_to_analyze)} genes
                    for the first condition were not found in the second"))
    }
    if (length(genes_to_analyze) != ncol(x_2)) {
        warning(glue("{ncol(x_2)-length(genes_to_analyze)} genes
                    for the second condition were not found in the first"))
    }
    list(x_1 = x_1[, genes_to_analyze, drop = FALSE],
         x_2 = x_2[, genes_to_analyze, drop = FALSE],
         genes_to_analyze = genes_to_analyze)
}

#' @title Run CSD analysis
#' @description Implements the CSD ranking scores of Voigt et al. 2017 and
#' adds observed correlations plus a Fisher z-test of
#' \eqn{H_0: \rho_1 = \rho_2} for each gene pair.
#' C/S/D values remain ranking scores. Differential-correlation calls should
#' use \code{fdrDiff} together with the effect-size labels from
#' \code{\link{classify_csd_pairs}}.
#' @param x_1 Numeric matrix, samples in rows, genes in columns, with gene
#' names as column names. Missing values are not allowed.
#' @param x_2 Numeric matrix for the second condition.
#' @param n_it Integer, number of bootstrap iterations. The original csdR
#' paper used 1000 iterations for stable top-edge lists; values below 100
#' trigger a warning.
#' @param nThreads Integer, number of threads.
#' @param verbose Logical, print progress.
#' @param iterations_gap Progress message interval when \code{verbose=TRUE}.
#' @param method Correlation method: \code{"spearman"} (default),
#' \code{"pearson"}, or \code{"bicor"}.
#' @param covariates_1,covariates_2 Optional covariates residualized within
#' each condition before correlation.
#' @return A \code{data.frame} of class \code{csd_res} with one row per gene
#' pair and columns:
#' \describe{
#' \item{Gene1, Gene2}{Gene names}
#' \item{rho1, rho2}{Bootstrap mean correlations}
#' \item{var1, var2}{Bootstrap variances}
#' \item{cVal, sVal, dVal}{CSD ranking scores}
#' \item{rhoObs1, rhoObs2}{Observed sample correlations}
#' \item{zDiff, pDiff, fdrDiff}{Fisher test of equal correlation and BH FDR}
#' }
#' @details Gene names must overlap. Sample sizes may differ. Only shared
#' genes are analysed.
#' @references Voigt A, Nowick K and Almaas E (2017). PLOS Computational
#' Biology 13(9): e1005739.
#' @examples
#' data("sick_expression")
#' data("normal_expression")
#' cor_res <- run_csd(
#'     x_1 = sick_expression[, 1:30], x_2 = normal_expression[, 1:30],
#'     n_it = 20, nThreads = 1L, verbose = FALSE
#' )
#' @export
run_csd <- function(x_1, x_2, n_it = 20L, nThreads = 1L,
                    verbose = TRUE, iterations_gap = 1L,
                    method = c("spearman", "pearson", "bicor"),
                    covariates_1 = NULL,
                    covariates_2 = NULL) {
    method <- match.arg(method)
    validated_matrices <- validate_csd_input(x_1, x_2)
    if (n_it < 100L) {
        warning("n_it < 100: C/S/D rankings can be unstable; the csdR paper used 1000 bootstrap iterations")
    }
    x_1 <- validated_matrices$x_1
    x_2 <- validated_matrices$x_2
    genes_to_analyze <- validated_matrices$genes_to_analyze
    if (!is.null(covariates_1)) {
        x_1 <- residualize_expression(x_1, covariates_1)
    }
    if (!is.null(covariates_2)) {
        x_2 <- residualize_expression(x_2, covariates_2)
    }
    if (verbose) {
        log_progress(glue("Running CSD with
\t                  {nrow(x_1)} samples from condition 1
\t                  {nrow(x_2)} samples from condition 2
\t                  Number of genes: {length(genes_to_analyze)}
\t                  Number of bootstrap iterations: {n_it}
\t                  Correlation method: {method}
\t                  Number of threads: {nThreads}"))
        log_progress("Running correlation bootstrapping on first condition...")
    }
    res_1 <- run_cor_bootstrap(x_1,
        n_it = n_it, nThreads = nThreads, verbose = verbose,
        iterations_gap = iterations_gap, method = method
    )
    if (verbose) {
        log_progress("Running correlation bootstrapping on second condition...")
    }
    res_2 <- run_cor_bootstrap(x_2,
        n_it = n_it, nThreads = nThreads, verbose = verbose,
        iterations_gap = iterations_gap, method = method
    )
    if (verbose) {
        log_progress("Summarizing results")
    }
    csd_df <- summarizeResults(
        res_1 = res_1, res_2 = res_2,
        n_threads = nThreads
    )
    csd_df <- add_differential_inference(
        csd_df, x_1, x_2, method = method, nThreads = nThreads
    )
    attr(csd_df, "method") <- method
    class(csd_df) <- c("csd_res", class(csd_df))
    if (verbose) {
        log_progress("Returning from CSD procedure...")
    }
    csd_df
}
