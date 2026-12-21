## =========================================================================
## Internal input-validation helpers. Not exported.
## =========================================================================

#' @keywords internal
#' @noRd
.validate_string <- function(x, name) {
    if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
        stop(sprintf("`%s` must be a single non-empty character string.", name))
    }
    invisible(TRUE)
}

#' @keywords internal
#' @noRd
.validate_positive_integer <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x <= 0 || x != as.integer(x)) {
        stop(sprintf("`%s` must be a single positive integer.", name))
    }
    invisible(TRUE)
}

#' @keywords internal
#' @noRd
.validate_position <- function(x, name, genome_length = NULL) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
        stop(sprintf(
            "`%s` must be a single non-negative finite number.", name
        ))
    }
    if (!is.null(genome_length) && x > genome_length) {
        stop(sprintf(
            "`%s` (%g) exceeds `genome_length` (%g).",
            name, x, genome_length
        ))
    }
    invisible(TRUE)
}


## -------------------------------------------------------------------------
## Near-zero coverage diagnostics.
##
## Bins whose normalized coverage is close to zero sit at about
## log(epsilon) after the log transform, far below every other bin, and
## have very high leverage on log-linear decay fits. When such bins sit at
## the same positions in every sample (unmapped or repeat-masked reference
## regions) they are shared structure rather than noise: slope estimates
## then depend on `epsilon` and on the median normalization, and the mixed
## model attributes the structure to residual variance. The warning below
## points users to filter_low_coverage_bins().
## -------------------------------------------------------------------------

## Default minimum normalized coverage. A bin below this is below 5% of the
## sample's median bin coverage.
#' @keywords internal
#' @noRd
.LOW_COV_THRESHOLD <- 0.05

## Logical vector, TRUE for rows whose normalized coverage is below
## `min_norm_cov`. Uses `norm_cov` when present and otherwise
## exp(log_norm_cov), which equals norm_cov + epsilon. NA coverage is
## never flagged.
#' @keywords internal
#' @noRd
.low_coverage_flag <- function(combined, min_norm_cov = .LOW_COV_THRESHOLD) {
    cov <- if ("norm_cov" %in% names(combined)) {
        combined$norm_cov
    } else if ("log_norm_cov" %in% names(combined)) {
        exp(combined$log_norm_cov)
    } else {
        return(rep(FALSE, nrow(combined)))
    }
    !is.na(cov) & cov < min_norm_cov
}

## Signal one warning of class "cda_low_coverage_warning" when any bin used
## in an analysis has near-zero normalized coverage. The class lets callers
## that run many internal refits (the random-anchor null) muffle it and
## warn once themselves. `combined` must already be restricted to the bins
## the analysis uses (after any `window` filter).
#' @keywords internal
#' @noRd
.warn_low_coverage <- function(combined, min_norm_cov = .LOW_COV_THRESHOLD) {
    flag <- .low_coverage_flag(combined, min_norm_cov)
    n_low <- sum(flag)
    if (n_low == 0L) return(invisible(FALSE))
    n_samp <- length(unique(combined$sample[flag]))
    msg <- sprintf(paste0(
        "%d of %d bins (%.1f%%) in %d sample(s) have normalized coverage ",
        "below %g. Near-zero bins sit at about log(epsilon) and have very ",
        "high leverage on log-linear decay fits: slope estimates can ",
        "depend on `epsilon` and on median normalization, and the mixed ",
        "model can lose power through inflated residual variance. ",
        "Consider filter_low_coverage_bins() before testing, or restrict ",
        "the analysis with `window`."),
        n_low, nrow(combined), 100 * n_low / nrow(combined), n_samp,
        min_norm_cov)
    warning(structure(
        class = c("cda_low_coverage_warning", "warning", "condition"),
        list(message = msg, call = NULL)))
    invisible(TRUE)
}

## Run `expr` with low-coverage warnings muffled.
#' @keywords internal
#' @noRd
.muffle_low_coverage <- function(expr) {
    withCallingHandlers(expr,
        cda_low_coverage_warning = function(w) invokeRestart("muffleWarning"))
}
