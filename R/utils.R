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


## -------------------------------------------------------------------------
## Anchor resolution.
##
## `distance_from_anchor` may already be present in `combined`, typically
## because the caller ran add_distance_from_anchor() as a separate step.
## Historically `anchor_position` was then ignored without comment, so a
## distance column built from the wrong anchor silently survived every
## later call that named the right one. Distances are now recomputed from
## `anchor_position` whenever it is supplied, and a disagreement is an
## error rather than a silent preference for the stored column.
## -------------------------------------------------------------------------

## Best-effort recovery of the anchor a distance column was built from.
## abs() loses the side, so both candidates from the first bin are tested
## against every bin; returns NA_real_ if neither is consistent.
#' @keywords internal
#' @noRd
.infer_anchor <- function(bin_mid, distance, tol = 1e-6) {
    if (length(bin_mid) == 0L) return(NA_real_)
    for (cand in c(bin_mid[1] - distance[1], bin_mid[1] + distance[1])) {
        if (max(abs(abs(bin_mid - cand) - distance)) <= tol) return(cand)
    }
    NA_real_
}

## Return `combined` with a `distance_from_anchor` column consistent with
## `anchor_position`. Errors if the two disagree.
#' @keywords internal
#' @noRd
.resolve_distance <- function(combined, anchor_position,
                            genome_length = NULL) {
    if (!"distance_from_anchor" %in% names(combined)) {
        if (is.null(anchor_position)) {
            stop("Provide `anchor_position` or a `distance_from_anchor` ",
                "column in `combined`.")
        }
        return(add_distance_from_anchor(combined, anchor_position,
            genome_length = genome_length))
    }

    ## Column present and no anchor named: nothing to check against.
    if (is.null(anchor_position)) return(combined)

    .validate_position(anchor_position, "anchor_position",
        genome_length = genome_length)

    ## Column present but no coordinates to verify it against.
    if (!"bin_mid" %in% names(combined)) return(combined)

    recomputed <- abs(combined$bin_mid - anchor_position)
    ok <- is.finite(recomputed) & is.finite(combined$distance_from_anchor)
    if (any(ok) &&
        max(abs(recomputed[ok] - combined$distance_from_anchor[ok])) > 1e-6) {
        implied <- .infer_anchor(combined$bin_mid[ok],
            combined$distance_from_anchor[ok])
        stop(sprintf(paste0(
            "`anchor_position` (%s) disagrees with the ",
            "`distance_from_anchor` column already present in `combined`%s. ",
            "The stored column is not silently preferred. Recompute it with ",
            "add_distance_from_anchor() using the anchor you intend, or ",
            "remove the column and pass `anchor_position` alone."),
            format(anchor_position, scientific = FALSE),
            if (is.na(implied)) "" else sprintf(
                ", which was computed from anchor %s",
                format(implied, scientific = FALSE))))
    }

    combined$distance_from_anchor <- recomputed
    combined
}


## -------------------------------------------------------------------------
## Near-zero bin handling at the analysis entry points.
##
## Simulation establishes that near-zero bins break calibration of the
## primary test outright: Type I error falls to 0.006 at dropout fractions
## as small as 0.5% of bins, and removing them returns it to nominal. The
## departure begins at the smallest fraction examined, so this is handled
## rather than reported, and `filter_low_coverage = FALSE` restores the
## previous warn-only behaviour for callers who need the unfiltered fit.
## -------------------------------------------------------------------------

#' @keywords internal
#' @noRd
.apply_low_coverage <- function(combined, filter_low_coverage,
                                min_norm_cov = .LOW_COV_THRESHOLD) {
    if (!is.logical(filter_low_coverage) ||
        length(filter_low_coverage) != 1L || is.na(filter_low_coverage)) {
        stop("`filter_low_coverage` must be TRUE or FALSE.")
    }
    if (!filter_low_coverage) {
        .warn_low_coverage(combined, min_norm_cov)
        return(combined)
    }

    flag <- .low_coverage_flag(combined, min_norm_cov)
    n_low <- sum(flag)
    if (n_low == 0L) return(combined)

    n_total <- nrow(combined)
    n_samp <- length(unique(combined$sample[flag]))
    out <- filter_low_coverage_bins(combined, min_norm_cov = min_norm_cov,
        quiet = TRUE)

    message(sprintf(paste0(
        "Removed %d of %d bins (%.1f%%) in %d sample(s) with normalized ",
        "coverage below %g before fitting. Pass ",
        "`filter_low_coverage = FALSE` to fit on all bins."),
        n_low, n_total, 100 * n_low / n_total, n_samp, min_norm_cov))

    ## Removing a large share of the data changes what is being estimated,
    ## which is worth more than a message. Genuine decay can carry far-field
    ## bins below the threshold at an anchor near a reference end.
    if (n_low / n_total > 0.25) {
        warning(structure(
            class = c("cda_low_coverage_warning", "warning", "condition"),
            list(message = sprintf(paste0(
                "%.1f%% of bins were below %g and have been removed. At an ",
                "anchor near a reference end, genuine decay can carry ",
                "far-field bins below the threshold; check that these are ",
                "dropouts rather than signal."),
                100 * n_low / n_total, min_norm_cov), call = NULL)))
    }
    out
}
