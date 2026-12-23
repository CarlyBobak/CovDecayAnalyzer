## =========================================================================
## Random-anchor null distribution and empirical p-value.
##
## Refits the linear mixed model at N random genomic anchor positions to
## build a null distribution of Kenward-Roger F-statistics for the
## distance-by-group interaction. The observed F-statistic at the anchor
## of scientific interest (e.g. OriLyt, genome start, genome end) is
## compared to this null to compute an empirical p-value.
##
## This addresses the question "is the group effect at this specific
## anchor stronger than what we would observe at a random genomic
## position?" and controls for the concern that any arbitrary anchor
## choice inflates false positives.
## =========================================================================


## Geometric diagnostic for the random-anchor null: the ratio of the shorter
## to the longer arm of data around the anchor. With a window, each arm is
## capped at the window half-width. Equals 1 for a central anchor and
## approaches 0 as the anchor approaches either end of the reference.
#' @keywords internal
#' @noRd
compute_arm_ratio <- function(anchor_position, genome_length, window = NULL) {
    left  <- anchor_position
    right <- genome_length - anchor_position
    if (!is.null(window)) {
        left  <- min(window, left)
        right <- min(window, right)
    }
    longest <- max(left, right)
    if (longest <= 0) return(NA_real_)
    min(left, right) / longest
}

## Emit the low-arm_ratio message used by null_distribution_F() and
## test_decay_significance().
#' @keywords internal
#' @noRd
.message_low_arm_ratio <- function(arm_ratio) {
    if (is.finite(arm_ratio) && arm_ratio < 0.3) {
        message(sprintf(paste0("arm_ratio = %s: the random-anchor null test ",
            "may be anticonservative at this geometry. See ",
            "test_decay_significance documentation for interpretation ",
            "guidance."), format(round(arm_ratio, 3))))
    }
    invisible(arm_ratio)
}


#' Build a null distribution of interaction F-statistics from random anchors
#'
#' Repeatedly refits the linear mixed model of [test_decay_slopes()] at
#' random anchor positions drawn uniformly from the genome, and returns
#' the vector of Kenward-Roger F-statistics for the distance-by-group
#' interaction at each random anchor. This vector is the null against
#' which the observed F at a scientifically-motivated anchor (e.g.
#' OriLyt) can be compared.
#'
#' @details
#'
#' The rationale is that a decay-vs-group interaction can arise at any
#' genomic position for many reasons (assembly artifacts, repetitive
#' regions, gene expression differences that happen to correlate with
#' treatment). To attribute a significant interaction specifically to
#' the anchor of interest, we need to show that the effect at that
#' anchor is stronger than at random positions elsewhere in the genome.
#' This is exactly what the null distribution provides.
#'
#' Each iteration:
#'
#' 1. Takes the next position from a draw, without replacement, from the
#'    integers in `[1, genome_length]` (optionally excluding a region
#'    near the observed anchor).
#' 2. Recomputes `distance_from_anchor` for every bin relative to
#'    that random position.
#' 3. Refits the LMM and extracts the Kenward-Roger F-statistic for the
#'    `distance_from_anchor:group` interaction.
#'
#' If `n_random` exceeds the number of distinct integer positions
#' available (the genome length, minus any excluded region), all
#' available positions are used and a warning reports both numbers.
#'
#' Failed fits (those that raise an error) are dropped. The returned
#' vector length may therefore be smaller than `n_random`. The number of
#' dropped fits is attached to the result as the `"n_failed"` attribute
#' and is reported by [test_decay_significance()].
#'
#' Anchor positions are sampled without replacement, so no position is
#' used twice and the null contains at most as many distinct anchors as
#' there are allowed integer positions. The draws are not independent
#' in an effective sense: with bins wider than one base pair, anchors in
#' the same bin give nearly identical F-statistics, and nearby anchors
#' with overlapping windows give correlated ones. The effective number
#' of independent null values is therefore smaller than `n_random`.
#'
#' The empirical p-value computed from this null by [empirical_pvalue()]
#' uses the `(k + 1) / (n + 1)` form. We use it as a conservative
#' convention: counting the observed statistic as one member of the
#' reference set keeps the p-value strictly above zero and never reports
#' a smaller value than `k / n` would. Phipson and Smyth (2010) derive
#' this form for Monte Carlo p-values from randomly drawn permutations;
#' the anchor null here is a different resampling scheme, so the
#' reference motivates the convention rather than proving it exact. Its
#' validity as a test of anchor specificity rests on the assumption that
#' the observed anchor is exchangeable with the sampled anchors under
#' the null that nothing is special about it.
#'
#' Runtime scales linearly in `n_random` times the cost of one LMM fit.
#' On typical HCMV data (~30 samples, ~240 bins each), one fit takes on
#' the order of one to a few seconds, so `n_random = 500` on one core
#' takes roughly 10 to 30 minutes. Parallelize with `BPPARAM =
#' BiocParallel::MulticoreParam(workers = N)`.
#'
#' @param combined A data.frame or tibble from [load_all_samples()].
#'   Must contain columns `sample`, `group`, `bin_mid`, and
#'   `log_norm_cov`. A pre-computed `distance_from_anchor` column is
#'   dropped with a message, because each random-anchor refit must
#'   recompute distances from its own anchor.
#' @param genome_length Positive integer. Reference genome length in
#'   base pairs. Random anchor positions are drawn uniformly from
#'   `[1, genome_length]`.
#' @param n_random Positive integer. Number of random anchor positions.
#'   Default 500. The minimum achievable empirical p-value is
#'   approximately `1 / (n_random + 1)`, so higher values give finer
#'   resolution at the tail; 500 is a reasonable default for typical
#'   experimental screens, 1000 or more for publication-grade
#'   significance claims.
#' @param window Optional positive numeric scalar. Passed through
#'   unchanged to each random-anchor call of [test_decay_slopes()].
#'   Use the same value that will be used at the observed anchor of
#'   interest, so the null and observed statistics come from
#'   comparable fits.
#' @param exclude Optional length-2 numeric vector `c(low, high)`. If
#'   supplied, random positions falling in `[low, high]` are rejected.
#'   Useful for excluding a band around a known anchor of interest so
#'   the null does not include overlapping windows. Ignored if `NULL`.
#' @param seed Optional integer. Sets `set.seed()` for reproducibility
#'   of the sampled positions. If `NULL`, no seed is set.
#' @param BPPARAM A `BiocParallel::BiocParallelParam` instance
#'   controlling parallelism. Default [BiocParallel::SerialParam()].
#'   Use [BiocParallel::MulticoreParam] on Unix-like systems or
#'   [BiocParallel::SnowParam] on Windows.
#' @param anchor_position Optional non-negative numeric scalar. The
#'   observed anchor of interest. It is not used to draw the random
#'   anchors; if supplied, it is used only to compute the `arm_ratio`
#'   geometric diagnostic (see Details), which is returned as an
#'   attribute and triggers a message when it is below 0.3.
#' @param filter_low_coverage Logical. Passed to [test_decay_slopes()] for
#'   every random-anchor refit. If `TRUE` (default), bins whose normalized
#'   coverage is below 0.05 of the sample median are removed before each
#'   fit. Set `FALSE` to fit on all bins. Either way the bins are reported
#'   once here rather than once per refit.
#'
#' @details
#'
#' **Geometric diagnostic (`arm_ratio`).** When `anchor_position` is
#' supplied, the result carries the attribute `"arm_ratio"`,
#' `min(a, L - a) / max(a, L - a)` for anchor `a` and genome length `L`.
#' With a `window`, each arm is first capped at `window`, so the ratio
#' is `min(min(window, a), min(window, L - a)) / max(min(window, a),
#' min(window, L - a))`. A value near 1 means the anchor has a
#' symmetric two-arm geometry; a value near 0 means one arm is much
#' shorter than the other. Uniformly drawn random anchors include
#' positions near the genome ends, whose geometry differs from that of
#' a central anchor, so the empirical null is not geometry-matched.
#' In the single calibration simulation run so far (two groups of five
#' samples, no true effect, anchor at the genome center so that
#' `arm_ratio` = 1, 5 kb bins), the empirical p-value rejected at
#' nominal 0.05 in 3.2% of datasets, which is conservative. Low
#' `arm_ratio` is anticipated to be anticonservative by the geometric
#' mechanism, but this has not been characterized empirically; a message
#' is emitted when `arm_ratio` is below 0.3. Treat the result as a
#' diagnostic, not as a strict alpha-controlled hypothesis test.
#'
#' @return A numeric vector of length at most `n_random` containing
#'   the Kenward-Roger F-statistics from successful fits at the
#'   sampled random anchor positions. Non-finite values from failed
#'   fits are removed. The vector is also shorter than `n_random`, with
#'   a warning, when fewer than `n_random` anchor positions are
#'   available. The attribute `"n_failed"` holds the number of anchors
#'   whose fit failed and was dropped. If `anchor_position` is supplied,
#'   the attribute `"arm_ratio"` holds the geometric diagnostic.
#'
#' @references
#' Phipson B, Smyth GK (2010). Permutation p-values should never be
#' zero: calculating exact p-values when permutations are randomly
#' drawn. *Statistical Applications in Genetics and Molecular Biology*
#' 9(1), Article 39. \doi{10.2202/1544-6115.1585}
#'
#' @seealso [empirical_pvalue()] for the p-value formula that consumes
#'   this null; [test_decay_significance()] for the end-to-end wrapper.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' fake <- do.call(rbind, lapply(paste0("s", 1:8), function(sname) {
#'     grp <- if (as.integer(sub("s", "", sname)) <= 4) "g1" else "g2"
#'     tibble::tibble(
#'         sample = sname, group = grp,
#'         bin_mid = seq(500, 100000, by = 1000),
#'         log_norm_cov = rnorm(100, sd = 0.5)
#'     )
#' }))
#' null_F <- null_distribution_F(
#'     fake, genome_length = 100000, n_random = 10, seed = 1
#' )
#' summary(null_F)
#' }
#'
#' @importFrom BiocParallel bplapply SerialParam
#' @export
null_distribution_F <- function(combined,
                                genome_length,
                                n_random = 500L,
                                window = NULL,
                                exclude = NULL,
                                seed = NULL,
                                BPPARAM = BiocParallel::SerialParam(),
                                anchor_position = NULL,
                                filter_low_coverage = TRUE) {
    if (!is.data.frame(combined)) {
        stop("`combined` must be a data.frame or tibble.")
    }
    if ("distance_from_anchor" %in% names(combined)) {
        message("null_distribution_F: dropping pre-computed ",
            "distance_from_anchor column; random-anchor refits recompute ",
            "distances at each anchor.")
        combined$distance_from_anchor <- NULL
    }
    .validate_positive_integer(genome_length, "genome_length")
    .validate_positive_integer(n_random, "n_random")
    arm_ratio <- NULL
    if (!is.null(anchor_position)) {
        .validate_position(anchor_position, "anchor_position",
            genome_length = genome_length)
        arm_ratio <- compute_arm_ratio(anchor_position, genome_length, window)
        .message_low_arm_ratio(arm_ratio)
    }

    if (!is.null(exclude)) {
        if (!is.numeric(exclude) || length(exclude) != 2L ||
            any(!is.finite(exclude)) || exclude[1] >= exclude[2]) {
            stop("`exclude` must be a length-2 numeric vector c(low, high).")
        }
    }

    if (!is.null(seed)) {
        if (!is.numeric(seed) || length(seed) != 1L) {
            stop("`seed` must be a single integer or NULL.")
        }
        set.seed(as.integer(seed))
    }

    ## Sample positions without replacement from the allowed pool, which
    ## is the whole genome minus the excluded region if requested.
    allowed <- seq_len(genome_length)
    if (!is.null(exclude)) {
        # logical filter rather than setdiff(seq()); handles non-integer exclude bounds
        allowed <- allowed[allowed < exclude[1] | allowed > exclude[2]]
    }
    n_draw <- min(n_random, length(allowed))
    if (n_draw < n_random) {
        warning(sprintf(
            paste0("Requested n_random = %d but only %d allowed anchor ",
                "positions are available; using %d."),
            as.integer(n_random), length(allowed), n_draw
        ))
    }
    ## Index into `allowed` rather than calling sample() on it directly,
    ## which would treat a length-one pool as 1:allowed.
    candidate <- allowed[sample.int(length(allowed), size = n_draw)]

    ## Near-zero bins matter at every random anchor when the whole genome
    ## is fitted, so report once here and mute the per-anchor refits. Which
    ## report that is depends on `filter_low_coverage`: the refits remove
    ## the bins and say so, or keep them and warn. With a window the bins in
    ## play change with the anchor; the observed-anchor fit in
    ## test_decay_significance() is the one that is checked.
    if (is.null(window)) {
        invisible(.apply_low_coverage(
            combined[is.finite(combined$log_norm_cov), , drop = FALSE],
            filter_low_coverage))
    }

    F_list <- BiocParallel::bplapply(
        candidate,
        function(pos) {
            tryCatch(
                {
                    ## The observed-anchor fit and the null refits must
                    ## treat near-zero bins the same way, so the refits take
                    ## the same default. suppressMessages() keeps the
                    ## per-refit filter report from firing K times.
                    res <- suppressMessages(.muffle_low_coverage(
                        test_decay_slopes(
                            combined,
                            anchor_position     = pos,
                            window              = window,
                            quiet               = TRUE,
                            filter_low_coverage = filter_low_coverage
                        )))
                    res$F_stat
                },
                error = function(e) NA_real_
            )
        },
        BPPARAM = BPPARAM
    )
    F_vec <- as.numeric(unlist(F_list, use.names = FALSE))
    keep <- is.finite(F_vec)
    out <- F_vec[keep]
    attr(out, "n_failed") <- sum(!keep)
    if (!is.null(arm_ratio)) attr(out, "arm_ratio") <- arm_ratio
    out
}


#' Empirical (Monte Carlo) p-value with continuity correction
#'
#' Computes a right-tailed empirical p-value from an observed test
#' statistic and a null distribution obtained by resampling, using the
#' `(k + 1) / (n + 1)` continuity correction of Phipson & Smyth (2010).
#'
#' @details
#'
#' The formula is
#'
#' \deqn{p = (k + 1) / (n + 1)}{p = (k + 1) / (n + 1)}
#'
#' where `k` is the number of null values greater than or equal to the
#' observed statistic and `n` is the size of the null distribution.
#'
#' We use this form as a conservative convention. It keeps the p-value
#' strictly above zero and is never smaller than `k / n`; see Phipson &
#' Smyth (2010) for the case against zero Monte Carlo p-values.
#'
#' Non-finite values in `null_dist` are dropped before computation.
#'
#' The minimum achievable p-value is `1 / (length(null_dist) + 1)`, so
#' Monte Carlo p-values are always bounded strictly above zero.
#'
#' @param observed Numeric scalar. Observed test statistic, e.g. the
#'   F-statistic returned by [test_decay_slopes()] at an anchor of
#'   interest.
#' @param null_dist Numeric vector. Null distribution of the same test
#'   statistic, e.g. as returned by [null_distribution_F()]. Non-finite
#'   entries are dropped.
#'
#' @return A numeric scalar between `1 / (n + 1)` and 1, where `n` is
#'   the number of finite values in `null_dist`.
#'
#' @references
#' Phipson B, Smyth GK (2010). Permutation p-values should never be
#' zero: calculating exact p-values when permutations are randomly
#' drawn. *Statistical Applications in Genetics and Molecular Biology*
#' 9(1), Article 39. \doi{10.2202/1544-6115.1585}
#'
#' @seealso [null_distribution_F()], [test_decay_significance()].
#'
#' @examples
#' set.seed(1)
#' null_F <- rf(500, df1 = 3, df2 = 50)
#' empirical_pvalue(observed = 5, null_dist = null_F)
#' empirical_pvalue(observed = 100, null_dist = null_F)  # hits the floor
#'
#' @export
empirical_pvalue <- function(observed, null_dist) {
    if (!is.numeric(observed) || length(observed) != 1L ||
        !is.finite(observed)) {
        stop("`observed` must be a single finite numeric value.")
    }
    null_dist <- null_dist[is.finite(null_dist)]
    if (length(null_dist) == 0L) {
        stop("`null_dist` contains no finite values.")
    }
    (sum(null_dist >= observed) + 1L) / (length(null_dist) + 1L)
}


#' Test whether a specific anchor position shows an unusual group effect
#'
#' End-to-end wrapper for anchor-specificity testing. Fits the LMM at
#' the anchor position of interest to obtain an observed F-statistic
#' for the distance-by-group interaction, then builds a null
#' distribution of F-statistics at `n_random` random anchor positions
#' and returns an empirical p-value.
#'
#' @details
#'
#' This is the primary tool for answering the scientific question:
#' "does coverage decay around this specific anchor differ between
#' treatment groups by more than would be expected at a random
#' genomic position?"
#'
#' The empirical p-value complements, rather than replaces, the LMM
#' p-value at the anchor. The two answer different questions:
#'
#' - The LMM p-value asks: "given the observed data, how surprising
#'   is the observed group-by-distance interaction under the null
#'   that groups share a common slope?"
#' - The empirical p-value asks: "how surprising is the observed
#'   F-statistic under the null that there is nothing special about
#'   this anchor position, i.e. we would see a similar effect at any
#'   random genomic position?"
#'
#' A small LMM p-value combined with a large empirical p-value
#' indicates a real group effect that is not specific to the anchor.
#' A small empirical p-value with a small LMM p-value is the
#' publication-grade result: the effect is real *and* localized to
#' the anchor.
#'
#' **Interpreting the empirical p-value (`arm_ratio`).** The result
#' includes `arm_ratio`, `min(a, L - a) / max(a, L - a)` for anchor `a`
#' and genome length `L`; with a `window`, each arm is first capped at
#' `window`. A value near 1 means the anchor has a symmetric two-arm
#' geometry; a value near 0 means one arm is much shorter than the other.
#' The random anchors are drawn uniformly over the genome, so they
#' include positions near the ends whose geometry differs from that of a
#' central anchor; the null is not geometry-matched. In the single
#' calibration simulation run so far (two groups of five samples, no true
#' effect, anchor at the genome center so that `arm_ratio` = 1, 5 kb
#' bins), the empirical p-value rejected at nominal 0.05 in 3.2% of
#' datasets, which is conservative. Low `arm_ratio` is anticipated to be
#' anticonservative by the geometric mechanism, but this has not been
#' characterized empirically; a message is emitted when `arm_ratio` is
#' below 0.3. Treat the empirical p-value as a diagnostic for anchor
#' specificity, not as a strict alpha-controlled hypothesis test.
#'
#' Runtime is dominated by the `n_random` LMM refits inside the null
#' distribution, so use `BPPARAM = BiocParallel::MulticoreParam()` for
#' meaningful `n_random`.
#'
#' @param combined A data.frame or tibble from [load_all_samples()]. A
#'   pre-computed `distance_from_anchor` column is dropped with a
#'   message, so that the observed fit and the random-anchor refits
#'   all measure distance from their own anchor.
#' @param anchor_position Non-negative numeric scalar. Anchor
#'   coordinate of scientific interest, in base pairs (e.g. OriLyt
#'   coordinate).
#' @param genome_length Positive integer. Reference genome length,
#'   used to bound random anchor sampling.
#' @param n_random Positive integer. Number of random anchor positions
#'   used to build the null. Default 500.
#' @param window Optional positive numeric scalar. Restrict the fit to
#'   bins within `window` bp of the anchor. Passed through to both the
#'   observed fit and every random-anchor fit so the two are
#'   comparable.
#' @param exclude_radius Non-negative numeric scalar. If positive,
#'   exclude a band of width `2 * exclude_radius` centered on
#'   `anchor_position` from the random-anchor pool. Default is `0` (no
#'   exclusion) when `window` is `NULL` and `window` otherwise, which
#'   guarantees no overlap between random-anchor windows and the
#'   observed-anchor window. **Behavior change:** earlier versions
#'   defaulted to `0` regardless of `window`. To recover that behavior
#'   when supplying a `window`, pass `exclude_radius = 0` explicitly.
#' @param seed Optional integer. Random seed for reproducibility of
#'   the sampled random anchor positions.
#' @param BPPARAM A `BiocParallel::BiocParallelParam` instance
#'   controlling parallelism. Default [BiocParallel::SerialParam()].
#' @param filter_low_coverage Logical. If `TRUE` (default), bins whose
#'   normalized coverage is below 0.05 of the sample median are removed
#'   before fitting. The observed-anchor fit and the random-anchor refits
#'   are treated the same way, so the observed statistic and the null it is
#'   compared against are computed on the same footing. Set `FALSE` to fit
#'   on all bins.
#'
#' @return An S3 object of class `"decay_significance"`, a named list
#'   with elements:
#'   \describe{
#'     \item{`anchor_test`}{The `decay_test` object at
#'       `anchor_position`, as returned by [test_decay_slopes()].}
#'     \item{`null_F`}{Numeric vector of F-statistics from the random
#'       anchor positions (successful fits only).}
#'     \item{`n_null_failed`}{Integer. Number of random anchors whose fit
#'       failed and was dropped from `null_F`.}
#'     \item{`empirical_p`}{Numeric scalar. Empirical p-value for
#'       the observed F under the null distribution.}
#'     \item{`anchor_position`}{Anchor coordinate echoed for
#'       provenance.}
#'     \item{`arm_ratio`}{Numeric scalar in `[0, 1]`. Geometric
#'       diagnostic `min(a, L - a) / max(a, L - a)`, with each arm capped
#'       at `window` when a window is used. See Details.}
#'     \item{`genome_length`, `n_random`, `window`}{Inputs echoed for
#'       provenance.}
#'   }
#'
#' @references
#' Phipson B, Smyth GK (2010). Permutation p-values should never be
#' zero: calculating exact p-values when permutations are randomly
#' drawn. *Statistical Applications in Genetics and Molecular Biology*
#' 9(1), Article 39. \doi{10.2202/1544-6115.1585}
#'
#' @seealso [test_decay_slopes()], [null_distribution_F()],
#'   [empirical_pvalue()].
#'
#' @examples
#' \donttest{
#' ## Illustration only; this call is expensive because it refits the
#' ## LMM at n_random + 1 anchor positions. For real analyses, use
#' ## n_random = 500 or higher and pass a parallel BPPARAM.
#' # combined <- load_all_samples(meta, base_dir, bin_size = 1000,
#' #                              genome_length = 238080)
#' # res <- test_decay_significance(
#' #     combined,
#' #     anchor_position = oriLyt_anchor("TB40E5_JPK_MS_man"),  # 140000 bp
#' #     genome_length   = 238080,
#' #     n_random        = 500,
#' #     window          = 50000,
#' #     exclude_radius  = 50000,
#' #     seed            = 2026,
#' #     BPPARAM         = BiocParallel::MulticoreParam(workers = 8)
#' # )
#' # res$empirical_p
#' }
#'
#' @importFrom BiocParallel SerialParam
#' @export
test_decay_significance <- function(combined,
                                    anchor_position,
                                    genome_length,
                                    n_random = 500L,
                                    window = NULL,
                                    exclude_radius = if (is.null(window)) 0
                                        else window,
                                    seed = NULL,
                                    BPPARAM = BiocParallel::SerialParam(),
                                    filter_low_coverage = TRUE) {
    if (is.data.frame(combined) &&
        "distance_from_anchor" %in% names(combined)) {
        message("test_decay_significance: dropping pre-computed ",
            "distance_from_anchor column; random-anchor refits recompute ",
            "distances at each anchor.")
        combined$distance_from_anchor <- NULL
    }
    .validate_position(anchor_position, "anchor_position",
        genome_length = genome_length)
    arm_ratio <- compute_arm_ratio(anchor_position, genome_length, window)
    .message_low_arm_ratio(arm_ratio)
    if (!is.numeric(exclude_radius) || length(exclude_radius) != 1L ||
        !is.finite(exclude_radius) || exclude_radius < 0) {
        stop("`exclude_radius` must be a single non-negative number.")
    }

    anchor_test <- test_decay_slopes(
        combined,
        anchor_position     = anchor_position,
        window              = window,
        quiet               = TRUE,
        filter_low_coverage = filter_low_coverage
    )

    exclude <- if (exclude_radius > 0) {
        c(max(0, anchor_position - exclude_radius),
            min(genome_length, anchor_position + exclude_radius))
    } else NULL

    ## The observed-anchor fit above has already reported any near-zero
    ## bins, whether by removing them or by warning; do not repeat it from
    ## the null distribution.
    null_F <- suppressMessages(.muffle_low_coverage(null_distribution_F(
        combined,
        genome_length       = genome_length,
        n_random            = n_random,
        window              = window,
        exclude             = exclude,
        seed                = seed,
        BPPARAM             = BPPARAM,
        filter_low_coverage = filter_low_coverage
    )))

    n_null_failed <- attr(null_F, "n_failed")
    null_F <- as.numeric(null_F)

    p_emp <- empirical_pvalue(anchor_test$F_stat, null_F)

    structure(
        list(
            anchor_test     = anchor_test,
            null_F          = null_F,
            n_null_failed   = n_null_failed,
            empirical_p     = p_emp,
            anchor_position = anchor_position,
            arm_ratio       = arm_ratio,
            genome_length   = genome_length,
            n_random        = n_random,
            window          = window
        ),
        class = "decay_significance"
    )
}


#' Print method for decay_significance objects
#'
#' Prints a compact summary of a [test_decay_significance()] result,
#' showing the observed LMM F-statistic and p-value at the anchor,
#' the number of successful null fits, and the empirical p-value.
#'
#' @param x A `decay_significance` object.
#' @param digits Positive integer. Significant digits for numeric
#'   formatting. Default 4.
#' @param ... Ignored.
#'
#' @return `x` invisibly.
#'
#' @export
print.decay_significance <- function(x, digits = 4L, ...) {
    cat("Coverage decay significance test\n")
    cat("--------------------------------\n")
    cat(sprintf("Anchor position   : %s\n", format(x$anchor_position)))
    cat(sprintf("Window            : %s\n",
        if (is.null(x$window)) "full genome"
        else sprintf("+/- %g bp", x$window)))
    cat(sprintf("Observed F        : %s\n",
        format(round(x$anchor_test$F_stat, digits))))
    cat(sprintf("Anchor LMM p      : %s\n",
        format.pval(x$anchor_test$p_value, digits = digits)))
    n_ok <- length(x$null_F)
    if (is.null(x$n_null_failed)) {
        cat(sprintf("Null F fits       : %d of %d requested\n",
            n_ok, x$n_random))
    } else {
        cat(sprintf(
            "Null F fits       : %d of %d random anchors succeeded (%d dropped due to fit failure)\n",
            n_ok, n_ok + x$n_null_failed, x$n_null_failed))
    }
    cat(sprintf("Empirical p-value : %s\n",
        format.pval(x$empirical_p, digits = digits)))
    if (!is.null(x$arm_ratio)) {
        cat(sprintf("Arm ratio         : %s\n",
            format(round(x$arm_ratio, 3))))
    }
    invisible(x)
}
