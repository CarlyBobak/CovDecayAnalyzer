## =========================================================================
## Linear mixed-effects test of group differences in coverage decay.
##
## The model:
##   log_norm_cov ~ distance_from_anchor * group +
##                  (0 + distance_centered | sample)
## where distance_centered is distance_from_anchor shifted to its median
## over the analysis bins.
##
## Why the random effect is one-dimensional: median normalization forces
## each sample's log_norm_cov to have median zero over its bins, so a
## sample's intercept is a deterministic function of its slope. The two
## random effects span a single direction, and an unstructured 2x2
## covariance asks for three parameters to describe a one-parameter
## object; it fits on the boundary and reports a singular fit. Carrying
## the random effect on median-centered distance names that direction
## directly. See session-logs/memo-2026-12-15-intercept-slope-collinearity.md
## and simulations/results/explore/re-centered1d/.
##
## The null hypothesis of interest is that the distance-by-group interaction
## coefficient(s) are zero, i.e. all groups share a common decay slope. This
## is tested via a Kenward-Roger F test, which provides small-sample-
## corrected denominator degrees of freedom appropriate for the low
## per-group replication (n = 2 to 5) typical of these experiments.
##
## When the interaction is significant, pairwise group contrasts on the
## decay slope are obtained from emmeans.
##
## Numerical stability note: raw distances in base pairs can be very large
## (100 kb or more for viral genomes) while per-bp slopes are correspondingly
## tiny (~1e-5). The resulting design matrix condition number is far beyond
## double precision and Kenward-Roger's variance adjustment step fails with
## "system is computationally singular". We rescale distance internally to
## put its maximum in the 1-to-10 range and rescale reported slope estimates
## back to per-bp on output, so the user-facing API is unchanged.
## =========================================================================


#' Test group differences in coverage decay using a linear mixed model
#'
#' Fits a linear mixed-effects model to all bins across all samples
#' simultaneously and tests whether the rate of coverage decay with
#' distance from the anchor differs between treatment groups. This is
#' the recommended formal test in the CovDecayAnalyzer workflow.
#'
#' @section Statistical model:
#'
#' The fitted model is
#'
#' \deqn{y_{ij} = \beta_0 + \beta_1 \cdot d_{ij} +
#'                \sum_{g=2}^{G} \gamma_g \cdot I(group_i = g) +
#'                \sum_{g=2}^{G} \delta_g \cdot d_{ij} \cdot I(group_i = g) +
#'                u_i \cdot (d_{ij} - \tilde{d}) + \varepsilon_{ij}}{
#' y_ij = b0 + b1 * d_ij + sum(gamma_g * I(group_i = g))
#'        + sum(delta_g * d_ij * I(group_i = g)) + u_i * (d_ij - dmed)
#'        + e_ij}
#'
#' where `y_ij` is `log_norm_cov` for bin `j` of sample `i`, `d_ij` is
#' `distance_from_anchor`, `beta_0` and `beta_1` are the fixed intercept
#' and slope for the reference group, `gamma_g` and `delta_g` are fixed
#' group main-effects and group-by-distance interaction terms, `dmed` is
#' the median bin distance over the analysis window, and `u_i` is a
#' per-sample random deviation with `u_i ~ N(0, tau^2)`.
#'
#' @section Why the random effect is one-dimensional:
#'
#' Writing the random part as `u_i * (d_ij - dmed)` is the same as giving
#' each sample both a random intercept and a random slope, with the
#' intercept tied to the slope by `u_0i = -dmed * u_i`. That tie is not an
#' assumption imposed for parsimony; it is what the normalization already
#' forces. Coverage is normalized by each sample's median, so
#' `log_norm_cov` has median zero within every sample, and a sample's
#' height at the anchor is therefore determined by how fast it decays.
#' The two per-sample effects move along one direction, not two.
#'
#' An unstructured `(1 + d | sample)` covariance asks for three parameters
#' (two variances and a correlation) to describe that one-parameter
#' object. It is over-specified: the maximum-likelihood correlation goes
#' to -1, the fit sits on the boundary, and `lme4` reports it as singular.
#' Across 26 simulation cells spanning 2 and 3 groups, 2 to 5 samples per
#' group, three anchor positions, and dropout and heteroscedastic stress
#' families, the one-dimensional form matches the unstructured form's Type
#' I error and power at every cell while cutting singular fits by a factor
#' of four or more at every one: 0.53 to 0.02 at the worst two-group cell,
#' and 0.92 to 0.20 under heteroscedasticity
#' (`simulations/results/explore/re-centered1d/`).
#'
#' Centering matters. The same model with the random effect pinned at the
#' anchor, `(0 + d | sample)`, is badly anticonservative, with Type I error
#' of 0.42 to 0.69 against a nominal 0.05, because it forces every sample
#' through a common height at the anchor. The random effect has to be
#' carried on distance measured from the center of the analysis bins.
#'
#' @section Test and small-sample correction:
#'
#' The scientific hypothesis of "do groups differ in decay rate?"
#' corresponds to the joint hypothesis
#' `H0: delta_2 = delta_3 = ... = delta_G = 0`. This is tested as a
#' Type III F test on the `distance_from_anchor:group` interaction
#' using the Kenward-Roger denominator-degree-of-freedom approximation
#' (Kenward & Roger 1997), as implemented in `lmerTest` (Kuznetsova,
#' Brockhoff & Christensen 2017) on top of `lme4` (Bates et al. 2015).
#'
#' The Kenward-Roger correction is specifically designed for the
#' low-replication regime typical of these experiments (n = 2 to 5
#' samples per group). It adjusts both the fixed-effect variance
#' estimate and the denominator degrees of freedom to control Type I
#' error at the nominal level. Naive Wald or Satterthwaite tests can
#' be liberal in this regime; Kenward-Roger is the standard
#' recommendation.
#'
#' @section Pairwise contrasts:
#'
#' When the overall interaction is significant, per-group decay slopes
#' and Tukey-adjusted pairwise contrasts are extracted using
#' [emmeans::emtrends()] (Lenth 2024). This returns each group's
#' estimated slope with a confidence interval, and each pairwise slope
#' difference with a p-value adjusted for the number of contrasts.
#'
#' @section Numerical scaling:
#'
#' Distance from the anchor is internally rescaled to put its maximum
#' in the 1-to-10 range before fitting the LMM. This keeps the design
#' matrix well-conditioned and lets the Kenward-Roger variance
#' adjustment converge on inputs spanning tens or hundreds of kilobases,
#' where the raw-bp representation is numerically singular. Slope
#' estimates and their standard errors are converted back to per-bp
#' units on the way out, so the returned `group_slopes` and `pairwise`
#' tables report slopes in the same units the user expects
#' (log_norm_cov per base pair). The F-statistic and p-value are
#' invariant to this rescaling.
#'
#' The random-effects term is carried on scaled distance shifted to its
#' median, which is a further constant shift and so does not change the
#' fixed-effect slopes, the interaction F-statistic, or the p-value. The
#' shift that was applied is returned as `distance_center`, in base pairs.
#'
#' @param combined A data.frame or tibble from [load_all_samples()].
#'   Must contain columns `sample`, `group`, `bin_mid`, and
#'   `log_norm_cov`. If a `distance_from_anchor` column is already
#'   present, `anchor_position` is ignored.
#' @param anchor_position Non-negative numeric scalar. Reference
#'   coordinate for distance calculation. Ignored if `combined`
#'   already contains a `distance_from_anchor` column.
#' @param window Optional positive numeric scalar. If supplied, only
#'   bins within `window` base pairs of the anchor are used in the
#'   fit.
#' @param reml Logical. If `TRUE` (default), fit by restricted maximum
#'   likelihood (REML). REML is required for correct Kenward-Roger
#'   inference and should not be changed unless you have a specific
#'   reason.
#' @param quiet Logical. If `TRUE` (default), suppress convergence and
#'   singular-fit messages from `lme4`. Fitting errors are still raised
#'   to the caller.
#' @param filter_low_coverage Logical. If `TRUE` (default), bins whose
#'   normalized coverage is below 0.05 of the sample median are removed
#'   before fitting, and their number is reported in a message. On the log
#'   scale such a bin is not a small value but a distant one, and it exerts
#'   high leverage on every fit that contains it: in simulation, dropouts
#'   affecting as little as 0.5% of bins drive the Type~I error of this
#'   test down to 0.006, and removing the affected bins returns it to
#'   nominal. Set `FALSE` to fit on all bins and receive a warning instead.
#'   See
#'   [filter_low_coverage_bins()] for the filter applied on its own.
#'
#' @section Input requirements:
#'
#' At least two groups are required, and every group must contain at
#' least two samples. A group with a single sample is an error, not a
#' warning, because its slope is identifiable only through the
#' random-effects structure. The error names the offending group(s) and
#' their sample counts.
#'
#' @return An S3 object of class `"decay_test"`, a named list with
#'   elements:
#'   \describe{
#'     \item{`model`}{Fitted `lmerModLmerTest` object. Note that the
#'       fit's `distance_scaled` variable is internally rescaled, and the
#'       random-effects term is carried on `distance_centered`, for
#'       numerical stability and identifiability; see Numerical scaling
#'       and Why the random effect is one-dimensional.}
#'     \item{`anova_table`}{Kenward-Roger ANOVA table for the fixed
#'       effects.}
#'     \item{`F_stat`}{Numeric scalar. F-statistic for the
#'       distance-by-group interaction.}
#'     \item{`df1`, `df2`}{Numerator and Kenward-Roger denominator
#'       degrees of freedom for the interaction test.}
#'     \item{`p_value`}{Numeric scalar. P-value for the interaction
#'       test.}
#'     \item{`group_slopes`}{Tibble of estimated per-group slopes
#'       (per base pair) with confidence intervals.}
#'     \item{`pairwise`}{Tibble of pairwise group slope contrasts
#'       (per base pair), Tukey-adjusted.}
#'     \item{`singular`}{Logical. `TRUE` if `lme4::isSingular()` reports
#'       the fit is singular (a variance component or correlation on the
#'       boundary). Kenward-Roger results from a singular fit should be
#'       interpreted with caution.}
#'     \item{`conv_code`}{Integer, or `NULL` if the optimizer reported
#'       none. Convergence code from the optimizer (`0` is success).}
#'     \item{`tau_slope`}{Numeric scalar, non-negative. Estimated
#'       between-sample SD of the decay slope, in log_norm_cov per base
#'       pair. This is the `tau` argument of [compute_tau_eff()]. A value
#'       of exactly `0` is a boundary estimate meaning no between-sample
#'       slope variation was detectable; it is a legitimate estimate, not
#'       an error, and is most common at two samples per group.}
#'     \item{`sigma_resid`}{Numeric scalar. Residual SD of
#'       `log_norm_cov` at the analysis bin size. This is the `sigma`
#'       argument of [compute_tau_eff()].}
#'     \item{`n_samples`, `n_bins`}{Fit summary statistics.}
#'     \item{`anchor_position`, `window`}{Inputs echoed for
#'       provenance.}
#'     \item{`distance_scale`}{Internal scaling factor used to
#'       rescale distance before fitting.}
#'     \item{`distance_center`}{Numeric scalar, in base pairs. The
#'       median bin distance that the random-effects term is centered
#'       on.}
#'   }
#'
#' @references
#' Bates D, Machler M, Bolker B, Walker S (2015). Fitting linear
#' mixed-effects models using lme4. *Journal of Statistical Software*
#' 67(1):1-48. \doi{10.18637/jss.v067.i01}
#'
#' Kuznetsova A, Brockhoff PB, Christensen RHB (2017). lmerTest package:
#' Tests in linear mixed effects models. *Journal of Statistical Software*
#' 82(13):1-26. \doi{10.18637/jss.v082.i13}
#'
#' Kenward MG, Roger JH (1997). Small sample inference for fixed effects
#' from restricted maximum likelihood. *Biometrics* 53(3):983-997.
#' \doi{10.2307/2533558}
#'
#' Lenth RV (2024). emmeans: Estimated Marginal Means, aka Least-Squares
#' Means. R package.
#' \url{https://CRAN.R-project.org/package=emmeans}
#'
#' @seealso
#' [fit_decay_slopes()] for a per-sample diagnostic view;
#' [test_decay_significance()] for the wrapper that combines this test
#' with a random-anchor null distribution.
#'
#' @examples
#' \donttest{
#' extdata_dir <- system.file("extdata", package = "CovDecayAnalyzer")
#' meta <- read.csv(
#'     file.path(extdata_dir, "sample_metadata.csv"),
#'     stringsAsFactors = FALSE
#' )
#' meta$coverage_file <- breseq_coverage_paths(meta$sample, extdata_dir)
#' combined <- load_all_samples(
#'     sample_metadata = meta,
#'     bin_size        = 100,
#'     genome_length   = 2000
#' )
#' res <- test_decay_slopes(combined, anchor_position = 1000)
#' res
#' res$pairwise
#' }
#'
#' @importFrom lmerTest lmer
#' @importFrom lme4 lmerControl isSingular VarCorr
#' @importFrom stats anova median sigma
#' @importFrom emmeans emtrends
#' @importFrom graphics pairs
#' @importFrom tibble as_tibble
#' @export
test_decay_slopes <- function(combined,
                            anchor_position = NULL,
                            window = NULL,
                            reml = TRUE,
                            quiet = TRUE,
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
    if (!is.logical(reml) || length(reml) != 1L) {
        stop("`reml` must be TRUE or FALSE.")
    }

    combined <- .resolve_distance(combined, anchor_position)

    if (!is.null(window)) {
        if (!is.numeric(window) || length(window) != 1L ||
            !is.finite(window) || window <= 0) {
            stop("`window` must be a single positive finite number.")
        }
        combined <- combined[combined$distance_from_anchor <= window, ,
            drop = FALSE]
    }

    combined <- combined[is.finite(combined$log_norm_cov) &
        is.finite(combined$distance_from_anchor), , drop = FALSE]
    combined <- .apply_low_coverage(combined, filter_low_coverage)
    combined$group <- factor(combined$group)

    n_groups <- length(unique(combined$group))
    if (n_groups < 2L) {
        stop("Need at least two groups to test group differences.")
    }

    ## Every group needs at least two samples; a singleton group's slope
    ## is estimable only through the random-effects structure.
    per_group <- vapply(
        split(combined$sample, combined$group),
        function(s) length(unique(s)),
        integer(1L)
    )
    thin <- per_group[per_group < 2L]
    if (length(thin) > 0L) {
        msgs <- sprintf("Group '%s' has only %d sample", names(thin), thin)
        stop(paste0(paste(msgs, collapse = "; "),
            "; at least 2 samples per group are required."))
    }
    n_samples <- length(unique(combined$sample))
    if (n_samples < 3L) {
        stop("Need at least three samples for random-effects fitting.")
    }

    ## ---- Numerical rescaling of distance for LMM stability ------------
    ## Choose a scale so max(distance) lands in the 1-to-10 range. This
    ## keeps the design matrix condition number in a range where
    ## Kenward-Roger's variance adjustment can converge without
    ## reporting "system is computationally singular".
    max_dist <- max(combined$distance_from_anchor, na.rm = TRUE)
    dist_scale <- if (max_dist > 10) max_dist / 10 else 1
    combined$distance_scaled <- combined$distance_from_anchor / dist_scale

    ## ---- Centering for the random-effects term ------------------------
    ## The random effect is carried on distance measured from the median
    ## analysis bin, not from the anchor. Median normalization makes a
    ## sample's height a function of its slope, so the per-sample effects
    ## span one direction; centering names that direction. Centering is a
    ## constant shift, so the fixed-effect slopes and the interaction test
    ## are unchanged. See the Statistical model section.
    dist_center <- stats::median(combined$distance_scaled)
    combined$distance_centered <- combined$distance_scaled - dist_center

    .maybe_quiet <- function(expr) {
        if (isTRUE(quiet)) {
            suppressMessages(suppressWarnings(expr))
        } else {
            expr
        }
    }

    fit <- .maybe_quiet(
        lmerTest::lmer(
            log_norm_cov ~ distance_scaled * group +
                (0 + distance_centered | sample),
            data = combined,
            REML = reml,
            control = lme4::lmerControl(
                check.conv.singular = "ignore",
                check.conv.grad     = "ignore",
                check.conv.hess     = "ignore"
            )
        )
    )

    ## Fit diagnostics. check.conv.* are set to "ignore" above so lme4
    ## does not warn; report the outcome here instead.
    singular  <- isSingular(fit)
    conv_opt  <- fit@optinfo$conv$opt
    conv_code <- if (is.null(conv_opt)) NULL else as.integer(conv_opt)

    ## Kenward-Roger ANOVA. F, df, and p are scale-invariant so no
    ## adjustment needed on this table.
    anova_tbl <- .maybe_quiet(
        stats::anova(fit, ddf = "Kenward-Roger")
    )
    interaction_row <- grep("distance_scaled:group",
        rownames(anova_tbl), value = TRUE)
    if (length(interaction_row) != 1L) {
        stop("Could not locate `distance_scaled:group` row in the ",
            "Kenward-Roger ANOVA table.")
    }
    F_stat <- anova_tbl[interaction_row, "F value"]
    df1    <- anova_tbl[interaction_row, "NumDF"]
    df2    <- anova_tbl[interaction_row, "DenDF"]
    p_val  <- anova_tbl[interaction_row, "Pr(>F)"]

    ## Rename ANOVA rownames to user-facing variable name.
    rownames(anova_tbl) <- gsub("distance_scaled",
        "distance_from_anchor", rownames(anova_tbl), fixed = TRUE)

    ## Per-group slope estimates and pairwise contrasts from emmeans.
    ## Note: `distance_scaled` is the variable emmeans knows about.
    ## The slope estimates come back in units of log_norm_cov per
    ## scaled-distance-unit. To report per bp, divide by dist_scale.
    emt <- .maybe_quiet(
        emmeans::emtrends(fit, ~ group, var = "distance_scaled")
    )
    group_slopes <- as.data.frame(emt)
    group_slopes <- .rescale_slope_frame(group_slopes, dist_scale,
        old_prefix = "distance_scaled",
        new_prefix = "distance_from_anchor")

    pairwise <- as.data.frame(
        .maybe_quiet(pairs(emt, adjust = "tukey"))
    )
    pairwise <- .rescale_slope_frame(pairwise, dist_scale)

    ## Variance components, surfaced on the result so callers do not have
    ## to reach into VarCorr with a hard-coded term name. The random slope
    ## is carried on `distance_centered`, a constant shift of
    ## `distance_scaled`, so its SD is in the same units as the fixed-effect
    ## slope and converts to per-bp by the same divisor.
    tau_slope <- unname(
        attr(lme4::VarCorr(fit)$sample, "stddev")[[1L]]
    ) / dist_scale
    sigma_resid <- stats::sigma(fit)

    structure(
        list(
            model           = fit,
            anova_table     = anova_tbl,
            F_stat          = as.numeric(F_stat),
            df1             = as.numeric(df1),
            df2             = as.numeric(df2),
            p_value         = as.numeric(p_val),
            singular        = singular,
            conv_code       = conv_code,
            group_slopes    = tibble::as_tibble(group_slopes),
            pairwise        = tibble::as_tibble(pairwise),
            tau_slope       = as.numeric(tau_slope),
            sigma_resid     = as.numeric(sigma_resid),
            n_samples       = n_samples,
            n_bins          = nrow(combined),
            anchor_position = anchor_position,
            window          = window,
            distance_scale  = dist_scale,
            distance_center = dist_center * dist_scale
        ),
        class = "decay_test"
    )
}


## Internal: rescale slope-like columns of an emmeans summary
## data.frame back to per-bp units. Optionally renames a column prefix
## (used by emtrends output where the trend column is named
## "distance_scaled.trend").
##
## Columns rescaled: any *.trend column, plus estimate, SE, lower.CL,
## upper.CL, asymp.LCL, asymp.UCL. The t.ratio, df, and p.value columns
## are scale-invariant and left as-is.
#' @keywords internal
#' @noRd
.rescale_slope_frame <- function(df, dist_scale,
                                 old_prefix = NULL,
                                 new_prefix = NULL) {
    slope_cols <- c(
        grep("\\.trend$", names(df), value = TRUE),
        intersect(names(df),
            c("estimate", "SE", "lower.CL", "upper.CL",
                "asymp.LCL", "asymp.UCL"))
    )
    for (cc in slope_cols) {
        df[[cc]] <- df[[cc]] / dist_scale
    }
    if (!is.null(old_prefix) && !is.null(new_prefix)) {
        names(df) <- gsub(old_prefix, new_prefix, names(df), fixed = TRUE)
    }
    df
}


#' Print method for decay_test objects
#'
#' Prints a compact summary of a [test_decay_slopes()] result.
#'
#' @param x A `decay_test` object.
#' @param digits Positive integer. Significant digits for numeric
#'   formatting. Default 4.
#' @param ... Ignored.
#'
#' @return `x` invisibly.
#'
#' @export
print.decay_test <- function(x, digits = 4L, ...) {
    cat("Coverage decay LMM test\n")
    cat("-----------------------\n")
    cat(sprintf("Anchor position : %s\n",
        if (is.null(x$anchor_position)) "<supplied via combined>"
        else format(x$anchor_position)))
    cat(sprintf("Window          : %s\n",
        if (is.null(x$window)) "full genome"
        else sprintf("+/- %g bp", x$window)))
    cat(sprintf("Samples fit     : %d\n", x$n_samples))
    cat(sprintf("Bins fit        : %d\n", x$n_bins))
    cat(sprintf("Slope SD (tau)  : %s per bp%s\n",
        format(signif(x$tau_slope, digits)),
        if (isTRUE(x$tau_slope == 0)) " (boundary; see note below)" else ""))
    cat(sprintf("Residual SD     : %s\n",
        format(signif(x$sigma_resid, digits))))
    cat("\nFixed-effect interaction (distance x group)\n")
    cat(sprintf("  F(%g, %.2f) = %s   p = %s\n",
        x$df1, x$df2,
        format(round(x$F_stat, digits)),
        format.pval(x$p_value, digits = digits)))
    ## With a single variance component a singular fit means exactly
    ## tau = 0, so report that directly rather than as a generic warning.
    if (isTRUE(x$tau_slope == 0)) {
        cat("\nNote: the between-sample slope SD is at its boundary of",
            "zero. No variation in\n  decay rate between samples was",
            "detectable at this sample size. The test\n  remains",
            "calibrated; read the estimate as an upper bound near zero,",
            "not as\n  evidence that samples decay identically.\n")
    } else if (isTRUE(x$singular)) {
        cat("Warning: model fit was singular; results should be",
            "interpreted with caution.\n")
    }
    if (!is.null(x$conv_code) && x$conv_code != 0L) {
        cat(sprintf(paste("Warning: optimizer reported convergence code",
            "%d; results should be interpreted with caution.\n"),
            x$conv_code))
    }
    cat("\nPer-group decay slopes (emtrends, per bp)\n")
    print(x$group_slopes, n = Inf)
    cat("\nPairwise group contrasts (Tukey-adjusted, per bp)\n")
    print(x$pairwise, n = Inf)
    invisible(x)
}
