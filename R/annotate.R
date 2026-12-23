#' @title Annotate CSD results with differential co-expression labels
#' @description Wrapper around \code{\link{classify_csd_pairs}}. Labels are
#' based on observed correlations, effect-size thresholds, and Fisher FDR,
#' not on whichever C/S/D ranking score happens to be largest.
#' @inheritParams classify_csd_pairs
#' @export
annotate_csd <- function(csd_df, condition_names = c("condition_1", "condition_2"),
                         fdr = 0.05, min_abs_rho = 0.3, weak_abs_rho = 0.2) {
    classify_csd_pairs(
        csd_df,
        fdr = fdr,
        min_abs_rho = min_abs_rho,
        weak_abs_rho = weak_abs_rho,
        condition_names = condition_names
    )
}

#' @title Select classified C, S and D gene pairs
#' @description Classifies pairs with \code{\link{classify_csd_pairs}} and
#' returns those labeled C, S, or D. Optionally keeps at most \code{n_pairs}
#' from each class, ranked by the corresponding original C/S/D score.
#' @param csd_df Result of \code{\link{run_csd}}.
#' @param n_pairs Maximum pairs to keep per class. \code{NULL} keeps all
#' classified pairs.
#' @inheritParams classify_csd_pairs
#' @return A \code{data.frame} of classified pairs.
#' @export
select_top_csd <- function(csd_df, n_pairs = NULL,
                           fdr = 0.05, min_abs_rho = 0.3, weak_abs_rho = 0.2,
                           condition_names = c("condition_1", "condition_2")) {
    classified <- classify_csd_pairs(
        csd_df,
        fdr = fdr,
        min_abs_rho = min_abs_rho,
        weak_abs_rho = weak_abs_rho,
        condition_names = condition_names
    )
    keep <- classified$label %in% c("C", "S", "D")
    out <- classified[keep, , drop = FALSE]
    if (is.null(n_pairs) || nrow(out) == 0L) {
        rownames(out) <- NULL
        return(out)
    }
    n_pairs <- as.integer(n_pairs)
    take <- function(lab, score) {
        sub <- out[out$label == lab, , drop = FALSE]
        if (nrow(sub) == 0L) {
            return(sub)
        }
        k <- min(n_pairs, nrow(sub))
        sub[partial_argsort(score[out$label == lab], k), , drop = FALSE]
    }
    res <- rbind(
        take("C", classified$cVal[keep]),
        take("S", classified$sVal[keep]),
        take("D", classified$dVal[keep])
    )
    rownames(res) <- NULL
    res
}
