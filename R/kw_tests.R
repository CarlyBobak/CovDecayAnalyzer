## =========================================================================
## Kruskal-Wallis with Dunn's post-hoc test on per-sample slopes.
##
## Stage one is the same as for the two-stage tests: one OLS slope per
## sample (fit_decay_slopes()). Stage two ranks the slopes and tests them
## across groups. Retained for reproducibility of analyses that used this
## rank-based route; the formal mixed-effects test is test_decay_slopes().
## =========================================================================

## Permutation settings of the permutation omnibus: exact enumeration when
## the number of distinct label assignments is at most .KW_PERM_MAX, else
## .KW_PERM_B random permutations.
.KW_PERM_MAX <- 2e5
.KW_PERM_B <- 2e4

## Run `expr` under a fixed seed and restore the caller's RNG state.
#' @keywords internal
#' @noRd
.with_local_seed <- function(seed, expr) {
    has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (has_seed) get(".Random.seed", envir = globalenv()) else NULL
    on.exit({
        if (is.null(old)) {
            if (exists(".Random.seed", envir = globalenv(),
                inherits = FALSE)) {
                rm(".Random.seed", envir = globalenv())
            }
        } else {
            assign(".Random.seed", old, envir = globalenv())
        }
    })
    set.seed(seed)
    expr
}

## Kruskal-Wallis H from group rank sums.
#' @keywords internal
#' @noRd
.kw_stat <- function(rank_sums, ng, N) {
    12 / (N * (N + 1)) * sum(rank_sums^2 / ng) - 3 * (N + 1)
}

## Rank sums of every assignment of `ranks` to groups of sizes `ng`.
#' @keywords internal
#' @noRd
.enum_rank_sums <- function(ranks, ng) {
    if (length(ng) == 1L) {
        return(matrix(sum(ranks), 1L, 1L))
    }
    ch <- combn(length(ranks), ng[1L])
    do.call(rbind, lapply(seq_len(ncol(ch)), function(j) {
        rest <- .enum_rank_sums(ranks[-ch[, j]], ng[-1L])
        cbind(sum(ranks[ch[, j]]), rest)
    }))
}

## Dunn's test on pooled ranks (normal approximation, no tie correction:
## slopes are continuous), Holm-adjusted. Returns the adjusted p-values,
## named "group1|group2".
#' @keywords internal
#' @noRd
.dunn_holm <- function(slope, group) {
    N <- length(slope)
    rk <- rank(slope)
    rbar <- tapply(rk, group, mean)
    ng <- tapply(rk, group, length)
    pr <- combn(names(rbar), 2L)
    z <- apply(pr, 2L, function(g) {
        (rbar[[g[1L]]] - rbar[[g[2L]]]) /
            sqrt(N * (N + 1) / 12 * (1 / ng[[g[1L]]] + 1 / ng[[g[2L]]]))
    })
    p <- 2 * pnorm(-abs(z))
    names(p) <- paste(pr[1L, ], pr[2L, ], sep = "|")
    p.adjust(p, method = "holm")
}

## Kruskal-Wallis omnibus with a permutation p-value, and permutation Dunn
## (Holm-adjusted) built from the same permutations.
#' @keywords internal
#' @noRd
.kw_perm <- function(slope, group, seed = NULL) {
    N <- length(slope)
    tab <- table(group)
    ng <- as.integer(tab)
    rk <- rank(slope)
    obs_sums <- as.numeric(tapply(rk, group, sum))
    H <- .kw_stat(obs_sums, ng, N)
    n_assign <- exp(lgamma(N + 1) - sum(lgamma(ng + 1)))
    ## `sums`: one row per permutation, one column per group (rank sums).
    if (n_assign <= .KW_PERM_MAX) {
        sums <- .enum_rank_sums(rk, ng)
        method <- "exact_enum"
    } else {
        g <- as.integer(group)
        draw <- function() {
            lab <- matrix(g[replicate(.KW_PERM_B, sample.int(N))], N,
                .KW_PERM_B)
            vapply(seq_along(ng), function(k) colSums(rk * (lab == k)),
                numeric(.KW_PERM_B))
        }
        sums <- if (is.null(seed)) draw() else .with_local_seed(seed, draw())
        method <- "random_perm"
    }
    tail_p <- function(stat_perm, stat_obs) {
        k <- sum(stat_perm >= stat_obs - 1e-9)
        if (method == "exact_enum") k / length(stat_perm)
        else (k + 1) / (nrow(sums) + 1)
    }
    Hp <- if (method == "exact_enum") {
        apply(sums, 1L, .kw_stat, ng = ng, N = N)
    } else {
        12 / (N * (N + 1)) * rowSums(sweep(sums^2, 2L, ng, "/")) -
            3 * (N + 1)
    }
    p <- tail_p(Hp, H)
    ## Permutation Dunn: |z| of every pair from the rank-sum differences
    ## over the same permutations (the pooled-rank standard error is
    ## constant across permutations for fixed group sizes), Holm adjusted.
    G <- length(ng)
    pr <- combn(G, 2L)
    se <- sqrt(N * (N + 1) / 12 * (1 / ng[pr[1L, ]] + 1 / ng[pr[2L, ]]))
    rbar <- function(sm) sweep(sm, 2L, ng, "/")
    zmat <- function(sm) {
        rb <- rbar(sm)
        abs(rb[, pr[1L, ], drop = FALSE] - rb[, pr[2L, ], drop = FALSE]) /
            rep(se, each = nrow(sm))
    }
    zp <- zmat(sums)
    zo <- drop(zmat(matrix(obs_sums, 1L)))
    raw <- vapply(seq_len(ncol(pr)), function(j) tail_p(zp[, j], zo[j]),
        numeric(1L))
    names(raw) <- paste(names(tab)[pr[1L, ]], names(tab)[pr[2L, ]], sep = "|")
    list(p = p, H = H, method = method,
        dunn_perm = p.adjust(raw, method = "holm"))
}


#' Kruskal-Wallis test of group differences in decay slope, with Dunn's
#' post-hoc comparisons
#'
#' Fits an ordinary least squares line of log-normalized coverage on
#' distance from the anchor in each sample, then ranks the per-sample
#' slopes and tests them across groups with the Kruskal-Wallis omnibus
#' test, followed by Dunn's pairwise comparisons. It takes the same input
#' as [test_decay_slopes()] and is retained for reproducibility of
#' analyses that used this rank-based route.
#'
#' @details
#'
#' **Variants.** Three combinations of omnibus test, post-hoc test, and
#' gating are available:
#' \itemize{
#'   \item `"chisq_ungated"` (default): chi-square omnibus
#'     ([stats::kruskal.test()]) with asymptotic Dunn comparisons, run
#'     regardless of the omnibus p-value. This is the historical lab
#'     convention.
#'   \item `"chisq_gated"`: the same chi-square omnibus and asymptotic
#'     Dunn comparisons, run only when the omnibus p-value is below 0.05.
#'   \item `"perm_gated"`: permutation omnibus with permutation Dunn
#'     comparisons, run only when the omnibus p-value is below 0.05.
#' }
#' The gated variants follow the two-stage convention under which pairwise
#' contrasts are interpreted only when the omnibus rejects.
#'
#' **Permutation omnibus.** The null distribution of the Kruskal-Wallis
#' statistic is built by enumerating every assignment of the observed
#' ranks to groups when there are at most 200,000 assignments, which gives
#' an exact p-value, and by 20,000 random permutations otherwise, in which
#' case the p-value is `(k + 1) / (B + 1)` and is not exact. Set `seed` to
#' make the random-permutation case reproducible. With exact enumeration
#' at two groups and three samples per group there are only 20 assignments,
#' so the smallest attainable two-sided p-value is 0.10 and the test cannot
#' reject at the 0.05 level, whatever the effect size.
#'
#' **Dunn comparisons.** Pairwise standardized rank-sum differences use the
#' pooled ranks and no tie correction, as the per-sample slopes are
#' continuous. The asymptotic version refers them to the normal
#' distribution; the permutation version refers them to their distribution
#' under the same permutations as the omnibus. Both are Holm-adjusted.
#' With two groups the omnibus test is the only comparison and no pairwise
#' table is returned.
#'
#' The chi-square approximation to the Kruskal-Wallis statistic can be
#' miscalibrated at small sample sizes; see the accompanying simulation
#' study.
#'
#' @param combined A data.frame or tibble from [load_all_samples()], with
#'   columns `sample`, `group`, `bin_mid`, and `log_norm_cov`. If it
#'   already has a `distance_from_anchor` column, that column is used and
#'   `anchor_position` is ignored, as in [test_decay_slopes()].
#' @param anchor_position Non-negative numeric scalar. Anchor coordinate
#'   in base pairs. Required unless `combined` has a
#'   `distance_from_anchor` column.
#' @param variant `"chisq_ungated"` (default), `"chisq_gated"`, or
#'   `"perm_gated"`. See Details.
#' @param window Optional positive numeric scalar. Restrict the fit to
#'   bins within `window` base pairs of the anchor, as in
#'   [test_decay_slopes()].
#' @param seed Optional integer. Seed for the random permutations of
#'   `variant = "perm_gated"` when enumeration is not possible. The
#'   caller's random-number state is restored afterwards. Ignored by the
#'   chi-square variants.
#' @param filter_low_coverage Logical. Passed to [fit_decay_slopes()]. If
#'   `TRUE` (default), bins whose normalized coverage is below 0.05 of the
#'   sample median are removed before the per-sample slopes are fit. Set
#'   `FALSE` to fit on all bins and receive a warning instead.
#'
#' @return An S3 object of class `"decay_kw"`, a named list with elements:
#'   \describe{
#'     \item{`method`}{Character. Description of the omnibus test.}
#'     \item{`variant`}{Character. The requested variant.}
#'     \item{`statistic`}{Numeric. Kruskal-Wallis H statistic.}
#'     \item{`df`}{Numeric. `G - 1`, the degrees of freedom of the
#'       chi-square reference (also reported for the permutation omnibus).}
#'     \item{`p_value`}{Numeric. Omnibus p-value.}
#'     \item{`omnibus_method`}{Character. `"chisq"`, `"exact_enum"`, or
#'       `"random_perm"`.}
#'     \item{`posthoc_run`}{Logical. Whether Dunn comparisons were
#'       computed.}
#'     \item{`posthoc_method`}{Character. `"asymptotic Dunn (Holm)"` or
#'       `"permutation Dunn (Holm)"`.}
#'     \item{`pairwise`}{Tibble (`group1`, `group2`, `p_adj`) with one row
#'       per pair of groups when there are three or more groups; `p_adj`
#'       is `NA` for every pair when a gated variant did not reject the
#'       omnibus. `NULL` for two groups.}
#'     \item{`note`}{Character or `NULL`. Explains skipped comparisons.}
#'     \item{`group_slopes`}{Tibble with one row per group: `group`,
#'       `n_samples`, `median_slope` (change in log coverage per bp).}
#'     \item{`sample_slopes`}{Tibble of per-sample slopes.}
#'     \item{`n_samples`, `n_groups`, `n_bins`}{Counts of samples, groups,
#'       and bins used.}
#'     \item{`anchor_position`, `window`}{Inputs echoed for provenance.}
#'     \item{`call`}{The matched call.}
#'   }
#'
#' @seealso [test_decay_slopes()] for the mixed-effects primary test;
#'   [test_decay_slopes_two_stage()] for the parametric two-stage
#'   alternative.
#'
#' @examples
#' set.seed(1)
#' fake <- do.call(rbind, lapply(1:9, function(i) {
#'     grp <- c("a", "b", "c")[(i - 1) %/% 3 + 1]
#'     slope <- c(a = -1e-5, b = -1e-5, c = -3e-5)[[grp]]
#'     tibble::tibble(
#'         sample = paste0("s", i), group = grp,
#'         bin_mid = seq(500, 100000, by = 1000),
#'         log_norm_cov = slope * seq(500, 100000, by = 1000) +
#'             rnorm(100, sd = 0.2)
#'     )
#' }))
#' test_decay_slopes_kw(fake, anchor_position = 0)
#'
#' @importFrom stats kruskal.test pnorm p.adjust median
#' @importFrom utils combn
#' @importFrom tibble tibble
#' @export
test_decay_slopes_kw <- function(combined,
                                 anchor_position = NULL,
                                 variant = c("chisq_ungated",
                                             "chisq_gated",
                                             "perm_gated"),
                                 window = NULL,
                                 seed = NULL,
                                 filter_low_coverage = TRUE) {
    cl <- match.call()
    variant <- match.arg(variant)
    if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L)) {
        stop("`seed` must be a single integer or NULL.")
    }
    prep <- .prepare_slope_data(combined, anchor_position, window,
        filter_low_coverage)
    sl <- prep$slopes
    G <- nlevels(sl$group)

    gated <- variant %in% c("chisq_gated", "perm_gated")
    if (variant == "perm_gated") {
        pm <- .kw_perm(sl$slope, sl$group,
            seed = if (is.null(seed)) NULL else as.integer(seed))
        omnibus_method <- pm$method
        method <- if (pm$method == "exact_enum") {
            "Kruskal-Wallis, exact permutation omnibus"
        } else {
            "Kruskal-Wallis, random-permutation omnibus"
        }
        H <- pm$H
        p_omni <- pm$p
        posthoc_method <- "permutation Dunn (Holm)"
    } else {
        kw <- kruskal.test(sl$slope, sl$group)
        omnibus_method <- "chisq"
        method <- "Kruskal-Wallis, chi-square omnibus"
        H <- unname(kw$statistic)
        p_omni <- kw$p.value
        posthoc_method <- "asymptotic Dunn (Holm)"
    }

    pairwise <- NULL
    posthoc_run <- FALSE
    note <- NULL
    if (G >= 3L) {
        if (!gated || p_omni < 0.05) {
            padj <- if (variant == "perm_gated") pm$dunn_perm
                else .dunn_holm(sl$slope, sl$group)
            posthoc_run <- TRUE
        } else {
            lv <- levels(sl$group)
            pr <- combn(lv, 2L)
            padj <- rep(NA_real_, ncol(pr))
            names(padj) <- paste(pr[1L, ], pr[2L, ], sep = "|")
            note <- paste0("Omnibus p-value >= 0.05 for a gated variant: ",
                "pairwise comparisons were not run and p_adj is NA.")
        }
        pr <- combn(levels(sl$group), 2L)
        pairwise <- tibble::tibble(
            group1 = pr[1L, ],
            group2 = pr[2L, ],
            p_adj  = unname(padj)
        )
    }

    by_group <- split(sl$slope, sl$group)
    group_slopes <- tibble::tibble(
        group        = names(by_group),
        n_samples    = as.integer(vapply(by_group, length, integer(1L))),
        median_slope = unname(vapply(by_group, median, numeric(1L)))
    )

    structure(
        list(
            method          = method,
            variant         = variant,
            statistic       = H,
            df              = G - 1,
            p_value         = p_omni,
            omnibus_method  = omnibus_method,
            posthoc_run     = posthoc_run,
            posthoc_method  = posthoc_method,
            pairwise        = pairwise,
            note            = note,
            group_slopes    = group_slopes,
            sample_slopes   = tibble::tibble(sample = sl$sample,
                group = as.character(sl$group), slope = sl$slope),
            n_samples       = nrow(sl),
            n_groups        = G,
            n_bins          = prep$n_bins,
            anchor_position = anchor_position,
            window          = window,
            call            = cl
        ),
        class = "decay_kw"
    )
}


#' Print method for decay_kw objects
#'
#' Prints the method, the omnibus test with a one-line interpretation, the
#' per-group median slopes, the pairwise comparisons (three or more
#' groups), and a sentence that can be pasted into a methods section.
#'
#' @param x A `decay_kw` object.
#' @param digits Positive integer. Significant digits for numeric
#'   formatting. Default 4.
#' @param ... Ignored.
#'
#' @return `x` invisibly.
#'
#' @export
print.decay_kw <- function(x, digits = 4L, ...) {
    cat("Coverage decay Kruskal-Wallis test\n")
    cat("----------------------------------\n")
    cat(sprintf("Method          : %s\n", x$method))
    cat(sprintf("Variant         : %s\n", x$variant))
    cat(sprintf("Anchor position : %s\n",
        if (is.null(x$anchor_position)) "<supplied via combined>"
        else format(x$anchor_position)))
    cat(sprintf("Window          : %s\n",
        if (is.null(x$window)) "full genome"
        else sprintf("+/- %g bp", x$window)))
    cat(sprintf("Data            : %d samples in %d groups, %d bins\n",
        x$n_samples, x$n_groups, x$n_bins))
    cat("\nOmnibus test of equal group slopes\n")
    cat(sprintf("  H = %s   df = %g   p = %s\n",
        format(round(x$statistic, digits)), x$df,
        format.pval(x$p_value, digits = digits)))
    cat(sprintf("  %s at alpha = 0.05\n",
        if (x$p_value < 0.05) "Rejects" else "Does not reject"))
    cat("\nPer-group median slopes (per bp)\n")
    print(x$group_slopes, n = Inf)
    if (!is.null(x$pairwise)) {
        cat(sprintf("\nPairwise comparisons (%s)\n", x$posthoc_method))
        pw <- x$pairwise
        pw$significant <- ifelse(is.na(pw$p_adj), "",
            ifelse(pw$p_adj < 0.05, "*", ""))
        print(pw, n = Inf)
        if (!is.null(x$note)) cat(x$note, "\n")
    }
    cat(sprintf(paste0("\nSummary: Per-sample decay slopes were compared ",
        "across %d groups (%d samples) with a %s (H = %s, p = %s).\n"),
        x$n_groups, x$n_samples, x$method,
        format(round(x$statistic, digits)),
        format.pval(x$p_value, digits = digits)))
    invisible(x)
}
