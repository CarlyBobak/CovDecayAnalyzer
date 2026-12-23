## =========================================================================
## Two-stage tests on per-sample slopes: pooled-variance and Welch.
##
## Stage one reduces each sample to one ordinary-least-squares slope of
## `log_norm_cov` on distance from the anchor (see fit_decay_slopes()).
## Stage two tests those slopes across groups. The formal mixed-effects
## test is test_decay_slopes(); these are the parametric alternatives.
## =========================================================================

## Shared first stage for the two-stage and Kruskal-Wallis tests. Mirrors
## the input checks of test_decay_slopes() so the functions are drop-in
## alternatives: same `combined` interface, same group and sample-count
## requirements. Returns the per-sample slopes with `group` as a factor.
#' @keywords internal
#' @noRd
.prepare_slope_data <- function(combined, anchor_position, window,
                                filter_low_coverage = TRUE) {
    if (!is.data.frame(combined)) {
        stop("`combined` must be a data.frame or tibble.")
    }
    required <- c("sample", "group", "bin_mid", "log_norm_cov")
    missing_cols <- setdiff(required, names(combined))
    if (length(missing_cols) > 0L) {
        stop(sprintf(
            "`combined` is missing required column(s): %s",
            paste(missing_cols, collapse = ", ")
        ))
    }
    if (length(unique(combined$group)) < 2L) {
        stop("Need at least two groups to test group differences.")
    }
    slopes <- fit_decay_slopes(combined,
        anchor_position = anchor_position, window = window,
        filter_low_coverage = filter_low_coverage)
    slopes <- as.data.frame(slopes)
    slopes$group <- factor(slopes$group)
    slopes$group <- droplevels(slopes$group)
    if (nlevels(slopes$group) < 2L) {
        stop("Need at least two groups to test group differences.")
    }
    per_group <- table(slopes$group)
    thin <- per_group[per_group < 2L]
    if (length(thin) > 0L) {
        msgs <- sprintf("Group '%s' has only %d sample", names(thin),
            as.integer(thin))
        stop(paste0(paste(msgs, collapse = "; "),
            "; at least 2 samples per group are required."))
    }
    list(slopes = slopes, n_bins = sum(slopes$n_bins))
}


#' Two-stage parametric test of group differences in decay slope
#'
#' Fits an ordinary least squares line of log-normalized coverage on
#' distance from the anchor in each sample, then tests the per-sample
#' slopes across groups with a pooled-variance or Welch test. It is a
#' simpler, widely understood alternative to the mixed-effects model in
#' [test_decay_slopes()], and takes the same input.
#'
#' @details
#'
#' **Stage one.** For each sample, `log_norm_cov` is regressed on
#' `distance_from_anchor` by [stats::lm()], through [fit_decay_slopes()],
#' and the slope is kept. Samples with too few bins are skipped by
#' [fit_decay_slopes()] with a warning.
#'
#' **Stage two.**
#' \itemize{
#'   \item Two groups, `variant = "pooled"`: pooled-variance
#'     [stats::t.test()] (`var.equal = TRUE`).
#'   \item Two groups, `variant = "welch"`: Welch's variance-corrected
#'     [stats::t.test()] (`var.equal = FALSE`).
#'   \item Three or more groups, either variant: classical one-way
#'     analysis of variance with pooled variance, the same F test as
#'     [stats::aov()]. The Welch variant currently reduces to this
#'     classical test at three or more groups, so the two variants differ
#'     only when there are exactly two groups.
#' }
#' For two groups the reported F statistic is the square of the t
#' statistic, with one numerator degree of freedom.
#'
#' With three or more groups, pairwise differences in mean slope are
#' tested by pairwise t tests that use the pooled standard deviation of
#' the one-way analysis of variance, with Holm adjustment.
#'
#' The two-stage test treats each sample's slope as one observation, so
#' it ignores differences in how precisely each sample's slope is
#' estimated. Its agreement with, and departures from, the mixed-effects
#' test are characterized in the accompanying simulation study.
#'
#' @param combined A data.frame or tibble from [load_all_samples()], with
#'   columns `sample`, `group`, `bin_mid`, and `log_norm_cov`. If it
#'   already has a `distance_from_anchor` column, that column is used and
#'   `anchor_position` is ignored, as in [test_decay_slopes()].
#' @param anchor_position Non-negative numeric scalar. Anchor coordinate
#'   in base pairs. Required unless `combined` has a
#'   `distance_from_anchor` column.
#' @param variant `"pooled"` (default) or `"welch"`. See Details.
#' @param window Optional positive numeric scalar. Restrict the fit to
#'   bins within `window` base pairs of the anchor, as in
#'   [test_decay_slopes()].
#' @param filter_low_coverage Logical. Passed to [fit_decay_slopes()]. If
#'   `TRUE` (default), bins whose normalized coverage is below 0.05 of the
#'   sample median are removed before the per-sample slopes are fit. Set
#'   `FALSE` to fit on all bins and receive a warning instead.
#'
#' @return An S3 object of class `"decay_two_stage"`, a named list with
#'   elements:
#'   \describe{
#'     \item{`method`}{Character. Name of the second-stage test.}
#'     \item{`variant`}{Character. The requested variant.}
#'     \item{`statistic`}{Numeric. The t statistic (two groups) or F
#'       statistic (three or more groups).}
#'     \item{`statistic_name`}{Character. `"t"` or `"F"`.}
#'     \item{`F_stat`}{Numeric. F statistic; the square of `statistic`
#'       when there are two groups.}
#'     \item{`df1`, `df2`}{Numeric. Numerator and denominator degrees of
#'       freedom of `F_stat` (`df1` is 1 for two groups; `df2` is the
#'       Welch degrees of freedom for `variant = "welch"` with two
#'       groups).}
#'     \item{`p_value`}{Numeric. Omnibus p-value.}
#'     \item{`group_slopes`}{Tibble with one row per group: `group`,
#'       `n_samples`, `mean_slope` (change in log coverage per bp),
#'       `se`, `lower_CL`, `upper_CL` (95% t interval of the mean).}
#'     \item{`pairwise`}{Tibble of Holm-adjusted pairwise contrasts
#'       (`group1`, `group2`, `estimate`, `p_adj`) when there are three
#'       or more groups; `NULL` for two groups, where the omnibus test is
#'       the only comparison.}
#'     \item{`sample_slopes`}{Tibble of per-sample slopes (`sample`,
#'       `group`, `slope`).}
#'     \item{`n_samples`, `n_groups`, `n_bins`}{Counts of samples, groups,
#'       and bins used.}
#'     \item{`anchor_position`, `window`}{Inputs echoed for provenance.}
#'     \item{`call`}{The matched call.}
#'   }
#'
#' @seealso [test_decay_slopes()] for the mixed-effects primary test;
#'   [test_decay_slopes_kw()] for the rank-based alternative;
#'   [fit_decay_slopes()] for the per-sample slopes.
#'
#' @examples
#' set.seed(1)
#' fake <- do.call(rbind, lapply(1:8, function(i) {
#'     grp <- if (i <= 4) "control" else "treated"
#'     slope <- if (grp == "control") -1e-5 else -2e-5
#'     tibble::tibble(
#'         sample = paste0("s", i), group = grp,
#'         bin_mid = seq(500, 100000, by = 1000),
#'         log_norm_cov = slope * seq(500, 100000, by = 1000) +
#'             rnorm(100, sd = 0.2)
#'     )
#' }))
#' res <- test_decay_slopes_two_stage(fake, anchor_position = 0)
#' res
#'
#' @importFrom stats t.test oneway.test pairwise.t.test sd qt
#' @importFrom tibble tibble
#' @export
test_decay_slopes_two_stage <- function(combined,
                                        anchor_position = NULL,
                                        variant = c("pooled", "welch"),
                                        window = NULL,
                                        filter_low_coverage = TRUE) {
    cl <- match.call()
    variant <- match.arg(variant)
    prep <- .prepare_slope_data(combined, anchor_position, window,
        filter_low_coverage)
    sl <- prep$slopes
    G <- nlevels(sl$group)

    if (G == 2L) {
        pooled <- identical(variant, "pooled")
        tt <- t.test(slope ~ group, data = sl, var.equal = pooled)
        method <- if (pooled) "Pooled-variance t-test on per-sample slopes"
            else "Welch t-test on per-sample slopes"
        statistic <- unname(tt$statistic)
        stat_name <- "t"
        F_stat <- statistic^2
        df1 <- 1
        df2 <- unname(tt$parameter)
        p_value <- tt$p.value
    } else {
        ow <- oneway.test(slope ~ group, data = sl, var.equal = TRUE)
        method <- "One-way ANOVA (pooled variance) on per-sample slopes"
        statistic <- unname(ow$statistic)
        stat_name <- "F"
        F_stat <- statistic
        df1 <- unname(ow$parameter[1L])
        df2 <- unname(ow$parameter[2L])
        p_value <- ow$p.value
    }

    by_group <- split(sl$slope, sl$group)
    n_g <- vapply(by_group, length, integer(1L))
    mean_g <- vapply(by_group, mean, numeric(1L))
    se_g <- vapply(by_group, function(x) sd(x) / sqrt(length(x)),
        numeric(1L))
    tcrit <- qt(0.975, n_g - 1L)
    group_slopes <- tibble::tibble(
        group      = names(by_group),
        n_samples  = as.integer(n_g),
        mean_slope = unname(mean_g),
        se         = unname(se_g),
        lower_CL   = unname(mean_g - tcrit * se_g),
        upper_CL   = unname(mean_g + tcrit * se_g)
    )

    pairwise <- NULL
    if (G >= 3L) {
        pw <- pairwise.t.test(sl$slope, sl$group, p.adjust.method = "holm",
            pool.sd = TRUE)
        pm <- pw$p.value
        idx <- which(!is.na(pm), arr.ind = TRUE)
        g1 <- colnames(pm)[idx[, "col"]]
        g2 <- rownames(pm)[idx[, "row"]]
        pairwise <- tibble::tibble(
            group1   = g1,
            group2   = g2,
            estimate = unname(mean_g[g1] - mean_g[g2]),
            p_adj    = pm[idx]
        )
    }

    structure(
        list(
            method          = method,
            variant         = variant,
            statistic       = statistic,
            statistic_name  = stat_name,
            F_stat          = F_stat,
            df1             = df1,
            df2             = df2,
            p_value         = p_value,
            group_slopes    = group_slopes,
            pairwise        = pairwise,
            sample_slopes   = tibble::tibble(sample = sl$sample,
                group = as.character(sl$group), slope = sl$slope),
            n_samples       = nrow(sl),
            n_groups        = G,
            n_bins          = prep$n_bins,
            anchor_position = anchor_position,
            window          = window,
            call            = cl
        ),
        class = "decay_two_stage"
    )
}


#' Print method for decay_two_stage objects
#'
#' Prints the method, the omnibus test with a one-line interpretation, the
#' per-group mean slopes with 95% intervals, the pairwise contrasts (three
#' or more groups), and a sentence that can be pasted into a methods
#' section.
#'
#' @param x A `decay_two_stage` object.
#' @param digits Positive integer. Significant digits for numeric
#'   formatting. Default 4.
#' @param ... Ignored.
#'
#' @return `x` invisibly.
#'
#' @export
print.decay_two_stage <- function(x, digits = 4L, ...) {
    cat("Coverage decay two-stage test\n")
    cat("-----------------------------\n")
    cat(sprintf("Method          : %s\n", x$method))
    cat(sprintf("Anchor position : %s\n",
        if (is.null(x$anchor_position)) "<supplied via combined>"
        else format(x$anchor_position)))
    cat(sprintf("Window          : %s\n",
        if (is.null(x$window)) "full genome"
        else sprintf("+/- %g bp", x$window)))
    cat(sprintf("Data            : %d samples in %d groups, %d bins\n",
        x$n_samples, x$n_groups, x$n_bins))
    cat("\nOmnibus test of equal group slopes\n")
    if (identical(x$statistic_name, "t")) {
        cat(sprintf("  t(%.2f) = %s   p = %s\n", x$df2,
            format(round(x$statistic, digits)),
            format.pval(x$p_value, digits = digits)))
    } else {
        cat(sprintf("  F(%g, %.2f) = %s   p = %s\n", x$df1, x$df2,
            format(round(x$statistic, digits)),
            format.pval(x$p_value, digits = digits)))
    }
    cat(sprintf("  %s at alpha = 0.05\n",
        if (x$p_value < 0.05) "Rejects" else "Does not reject"))
    cat("\nPer-group mean slopes (per bp, 95% interval)\n")
    print(x$group_slopes, n = Inf)
    if (!is.null(x$pairwise)) {
        cat("\nPairwise contrasts (Holm-adjusted)\n")
        pw <- x$pairwise
        pw$significant <- ifelse(pw$p_adj < 0.05, "*", "")
        print(pw, n = Inf)
    }
    cat(sprintf(paste0("\nSummary: Per-sample decay slopes were compared ",
        "across %d groups (%d samples) with a %s (%s = %s, p = %s).\n"),
        x$n_groups, x$n_samples,
        tolower(sub(" on per-sample slopes", "", x$method, fixed = TRUE)),
        x$statistic_name, format(round(x$statistic, digits)),
        format.pval(x$p_value, digits = digits)))
    invisible(x)
}
