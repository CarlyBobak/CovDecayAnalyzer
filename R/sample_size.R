## =========================================================================
## Sample size calculator for the primary decay-slope test
## (`test_decay_slopes()`), from the Tier 2 simulation power surface.
##
## Power is modeled as a noncentral-F power function in the standardized
## effect `Delta / tau_eff`:
##   ncp = k * n * (G - 1) / G * (Delta / tau_eff)^2
##   df1 = G - 1,  df2 = G * (n - 1) + df2_adj
## with `k` and `df2_adj` fit by binomial maximum likelihood to 400 Sobol
## points of the simulation study (stored in `R/sysdata.rda` as
## `fitted_surface`; see `simulations/scripts/build_fitted_surface.R`).
## =========================================================================

.MIN_SUPPORT_BINS <- 40L

#' Predicted power of the primary test from the fitted surface.
#' @keywords internal
#' @noRd
.surface_power <- function(x, n, G, alpha) {
    df1 <- G - 1
    df2 <- pmax(G * (n - 1) + fitted_surface$df2_adj, 1)
    ncp <- fitted_surface$k * n * (G - 1) / G * x^2
    stats::pf(stats::qf(1 - alpha, df1, df2), df1, df2, ncp = ncp,
        lower.tail = FALSE)
}

#' @keywords internal
#' @noRd
.validate_positive_number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
        stop(sprintf("`%s` must be a single positive finite number.", name))
    }
    invisible(TRUE)
}

## Internal: as above, but zero is admissible. Used for `tau`, which a
## pilot fit can legitimately estimate at exactly zero.
#' @keywords internal
#' @noRd
.validate_nonnegative_number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
        stop(sprintf(
            "`%s` must be a single non-negative finite number.", name))
    }
    invisible(TRUE)
}

#' Effective between-sample slope SD for the sample size calculator
#'
#' Computes `tau_eff`, the standard deviation of a single sample's estimated
#' decay slope, which combines the between-sample slope SD with the
#' within-sample residual noise carried through the bin design:
#' \deqn{\tau_{\mathrm{eff}} = \sqrt{\tau^2 + \sigma^2 / S_{xx}}}
#' where \eqn{S_{xx} = \sum_j (d_j - \bar d)^2} over the distances `d_j` of
#' the analysis bins from the anchor. The standardized effect
#' `Delta / tau_eff` is the quantity [calc_sample_size()] takes. This is the
#' definition used by the simulation study's data generator.
#'
#' Bins are fixed-width and tile the reference from position 1 to
#' `genome_length` (the last bin may be shorter). Bin distances are measured
#' from bin midpoints to `anchor`.
#'
#' @param tau Between-sample SD of the true decay slope, in log-coverage
#'   units per bp (the same units as the slopes `test_decay_slopes()`
#'   reports). A pilot estimate is the `tau_slope` element of a
#'   [test_decay_slopes()] result. Zero is admissible: a pilot that
#'   detected no between-sample slope variation returns `tau_slope = 0`,
#'   and `tau_eff` then reduces to the within-sample slope standard
#'   error. See Boundary estimates of tau.
#' @param sigma Within-sample residual SD of log normalized coverage at the
#'   analysis bin size (for a pilot, the `sigma_resid` element of a
#'   [test_decay_slopes()] result).
#' @param bin_size Analysis bin width in bp.
#' @param genome_length Length of the linear reference in bp.
#' @param anchor Anchor position in bp, on the same coordinates as the
#'   reference.
#' @param window Optional positive number. If supplied, only bins with
#'   midpoints within `window` bp of the anchor (inclusive) are used,
#'   matching the `window` argument of [fit_decay_slopes()].
#'
#' @return A single positive number: `tau_eff`, in the same units as `tau`.
#'   It is strictly positive whenever `sigma` is, including when `tau` is
#'   zero. When fewer than 40 bins enter the analysis, a message notes that
#'   the parametric power surface used by [calc_sample_size()]
#'   overestimates power at that support.
#'
#' @section Boundary estimates of tau:
#'
#' A pilot fit can return `tau = 0` exactly. This is a boundary estimate,
#' not a failure: it says the data showed no detectable between-sample
#' variation in decay rate, which is common at two samples per group. The
#' calculation still has an answer, because the two terms under the square
#' root are separate sources of uncertainty. With `tau = 0`, `tau_eff`
#' reduces to \eqn{\sigma / \sqrt{S_{xx}}}, the standard error of a single
#' sample's slope from its own bins, and the design question becomes "how
#' many samples do I need when the only noise is within-sample?".
#'
#' The answer is optimistic, and deliberately so: a pilot that failed to
#' detect between-sample variation has not shown there is none, and the
#' true `tau` is bounded below by zero but not above. Treat the returned
#' sample size as the smallest defensible number and plan above it. A
#' message is emitted when this path is taken. Re-running with a plausible
#' non-zero `tau` shows how fast the requirement grows.
#'
#' @seealso [calc_sample_size()], [calc_sample_size_from_params()]
#'
#' @examples
#' # A 238 kb genome at 5 kb bins, anchor at the midpoint
#' tau_eff <- compute_tau_eff(tau = 2e-6, sigma = 0.067, bin_size = 5000,
#'                            genome_length = 238080, anchor = 119040)
#' tau_eff
#' # Standardized effect for a slope difference of 3e-6
#' 3e-6 / tau_eff
#' # A pilot that detected no between-sample slope variation
#' compute_tau_eff(tau = 0, sigma = 0.067, bin_size = 5000,
#'                 genome_length = 238080, anchor = 119040)
#' @export
compute_tau_eff <- function(tau, sigma, bin_size, genome_length, anchor,
                            window = NULL) {
    .validate_nonnegative_number(tau, "tau")
    .validate_positive_number(sigma, "sigma")
    .validate_positive_integer(bin_size, "bin_size")
    .validate_positive_integer(genome_length, "genome_length")
    .validate_position(anchor, "anchor", genome_length)
    if (!is.null(window)) .validate_positive_number(window, "window")

    n_all <- as.integer(ceiling(genome_length / bin_size))
    bin_start <- (seq_len(n_all) - 1) * bin_size + 1
    bin_end <- pmin(bin_start + bin_size - 1, genome_length)
    d <- abs((bin_start + bin_end) / 2 - anchor)
    if (!is.null(window)) d <- d[d <= window]
    n_bins <- length(d)
    if (n_bins < 3L) {
        stop("Fewer than 3 bins remain; increase `window` or reduce `bin_size`.")
    }
    if (n_bins < .MIN_SUPPORT_BINS) {
        message("Note: with fewer than ", .MIN_SUPPORT_BINS,
            " analysis bins per sample, the parametric surface overestimates ",
            "power by approximately 0.03 on average. Consider decreasing ",
            "bin_size to increase n_bins per sample, or interpret the ",
            "returned sample size as an optimistic lower bound.")
    }
    if (tau == 0) {
        message("Note: `tau` is zero, a boundary estimate meaning no ",
            "between-sample variation in decay slope was detectable. ",
            "`tau_eff` reduces to the within-sample slope standard error, ",
            "sigma / sqrt(Sxx). The resulting sample size is the smallest ",
            "defensible one, because a pilot that detected no ",
            "between-sample variation has not shown there is none. ",
            "Re-run with a plausible non-zero `tau` to see how sensitive ",
            "the requirement is.")
    }
    sxx <- sum((d - mean(d))^2)
    sqrt(tau^2 + sigma^2 / sxx)
}

#' Sample size for the primary decay-slope test
#'
#' Finds the smallest number of samples per group for which the predicted
#' power of the primary test (`test_decay_slopes()`, the Kenward-Roger F
#' test of the group-by-distance interaction) reaches `target_power`, for a
#' balanced design in which one of `G` groups differs from the shared
#' reference slope.
#'
#' @details
#' Power is the noncentral-F power function with noncentrality
#' `k * n * (G - 1) / G * standardized_effect^2`, numerator df `G - 1` and
#' denominator df `G * (n - 1) + df2_adj`, where `k` and `df2_adj` were fit by
#' maximum likelihood to the simulation study's power surface (fitted
#' `k = 0.970`, `df2_adj = -0.068`). The standardized effect is
#' `Delta / tau_eff`,
#' where `Delta` is the slope difference between the differing group and
#' the reference and `tau_eff` comes from [compute_tau_eff()].
#'
#' The surface is fit to the simulation study's 400-point Sobol design and
#' is well-characterized for configurations with approximately 40 or more
#' analysis bins per sample (for example, genomes of 200 kb or longer at
#' the default 5 kb bin size, or genomes of 40 kb or longer at 1 kb bin
#' size). At shorter supports the method's power is modestly lower than
#' this prediction (approximately 0.02 bias in power, 0.048 residual SD)
#' due to small-support effects in the random-slope variance estimation.
#' The shortfall is not uniform: in the simulations it was about 0.04 below
#' 100 kb at 5 kb bins, about 0.01 from 100 to 150 kb, and negligible from
#' 150 kb. The returned sample size at short support is therefore an
#' optimistic lower bound.
#'
#' The Sobol design covered 2 to 12 samples per group, 2 to 4 groups, and
#' standardized effects from about 0.02 to 16; results outside that range
#' are extrapolations. The surface was fit at `alpha = 0.05`; other values
#' of `alpha` use the same noncentral-F model without separate validation.
#'
#' @param standardized_effect Positive number, `Delta / tau_eff`.
#' @param G Number of groups, an integer of at least 2.
#' @param target_power Target power, between 0 and 1. Default 0.80.
#' @param alpha Significance level. Default 0.05.
#' @param max_n Largest number of samples per group to consider. Default 50.
#'
#' @return A single integer, the smallest `n` in `2:max_n` with predicted
#'   power at least `target_power`. If no such `n` exists, `NA_integer_`
#'   with a warning that names the largest power reached.
#'
#' @seealso [compute_tau_eff()], [calc_sample_size_from_params()],
#'   [calc_power()] for the power at a given number of samples per group
#'
#' @examples
#' # One group differs by 1.5 effective between-sample SDs, three groups
#' calc_sample_size(standardized_effect = 1.5, G = 3)
#' # A weaker effect needs more samples per group
#' calc_sample_size(standardized_effect = 0.75, G = 2, target_power = 0.9)
#' @export
#' @importFrom stats pf qf
calc_sample_size <- function(standardized_effect, G, target_power = 0.80,
                             alpha = 0.05, max_n = 50L) {
    .validate_positive_number(standardized_effect, "standardized_effect")
    .validate_positive_integer(G, "G")
    if (G < 2) stop("`G` must be at least 2.")
    if (!is.numeric(target_power) || length(target_power) != 1L ||
        !is.finite(target_power) || target_power <= 0 || target_power >= 1) {
        stop("`target_power` must be a single number strictly between 0 and 1.")
    }
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) {
        stop("`alpha` must be a single number strictly between 0 and 1.")
    }
    .validate_positive_integer(max_n, "max_n")
    if (max_n < 2) stop("`max_n` must be at least 2.")

    n_grid <- 2:max_n
    power <- .surface_power(standardized_effect, n_grid, G, alpha)
    hit <- which(power >= target_power)
    if (length(hit) == 0L) {
        warning(sprintf(
            "Target power %.2f not reached at max_n = %d; maximum power achieved is %.3f.",
            target_power, max_n, max(power)))
        return(NA_integer_)
    }
    as.integer(n_grid[hit[1L]])
}

#' Sample size from raw variance parameters
#'
#' Convenience wrapper that composes [compute_tau_eff()] with
#' [calc_sample_size()]: it converts `tau`, `sigma` and the bin design to
#' `tau_eff`, forms `Delta / tau_eff`, and returns the sample size per
#' group. See [calc_sample_size()] for the surface and its validity domain.
#'
#' @inheritParams compute_tau_eff
#' @inheritParams calc_sample_size
#' @param Delta Slope difference to detect between the differing group and
#'   the reference, in the same units as `tau`.
#'
#' @return A single integer, as for [calc_sample_size()]. The message from
#'   [compute_tau_eff()] about small support is emitted once when fewer than
#'   40 bins enter the analysis.
#'
#' @seealso [compute_tau_eff()], [calc_sample_size()]
#'
#' @examples
#' calc_sample_size_from_params(tau = 2e-6, sigma = 0.067, Delta = 3e-6,
#'                              G = 2, bin_size = 5000,
#'                              genome_length = 238080, anchor = 119040)
#' @export
calc_sample_size_from_params <- function(tau, sigma, Delta, G, bin_size,
                                         genome_length, anchor,
                                         window = NULL, target_power = 0.80,
                                         alpha = 0.05, max_n = 50L) {
    .validate_positive_number(Delta, "Delta")
    tau_eff <- compute_tau_eff(tau, sigma, bin_size, genome_length, anchor,
        window)
    calc_sample_size(Delta / tau_eff, G, target_power = target_power,
        alpha = alpha, max_n = max_n)
}


#' Predicted power of the primary decay-slope test
#'
#' Returns the predicted power of `test_decay_slopes()` (the Kenward-Roger F
#' test of the group-by-distance interaction) for a balanced design with `n`
#' samples per group in which one of `G` groups differs from the shared
#' reference slope. It is the power function that [calc_sample_size()]
#' inverts: `calc_sample_size()` returns the smallest `n` at which this
#' function reaches a target power.
#'
#' @details
#' Power is the noncentral-F power function with noncentrality
#' `k * n * (G - 1) / G * standardized_effect^2`, numerator df `G - 1` and
#' denominator df `G * (n - 1) + df2_adj`, where `k` and `df2_adj` were fit by
#' maximum likelihood to the simulation study's power surface (fitted
#' `k = 0.970`, `df2_adj = -0.068`). The standardized effect is
#' `Delta / tau_eff`,
#' where `Delta` is the slope difference between the differing group and the
#' reference and `tau_eff` comes from [compute_tau_eff()].
#'
#' The validity domain is the same as for [calc_sample_size()]: the surface
#' was fit to a Sobol design with 2 to 12 samples per group, 2 to 4 groups
#' and standardized effects from about 0.02 to 16, at `alpha = 0.05` and at
#' approximately 40 or more analysis bins per sample. Values outside that
#' range are extrapolations. At fewer than 40 bins the method's power is
#' modestly lower than predicted (see [calc_sample_size()]). Neither
#' condition is checked here.
#'
#' `standardized_effect` and `n` may each be a vector, to evaluate a power
#' curve or a grid in one call. Their lengths must be equal, or one of them
#' must have length one.
#'
#' @param standardized_effect Positive numeric, `Delta / tau_eff`. May be a
#'   vector.
#' @param n Integer samples per group, at least 2. May be a vector.
#' @param G Number of groups, an integer of at least 2.
#' @param alpha Significance level. Default 0.05.
#'
#' @return A numeric vector of predicted powers between 0 and 1, of length
#'   `max(length(standardized_effect), length(n))`.
#'
#' @seealso [calc_sample_size()] for the inverse, [compute_tau_eff()] and
#'   [calc_sample_size_from_params()] for obtaining the standardized effect
#'   from variance parameters.
#'
#' @examples
#' # Power to detect an effect of 4 effective SDs with 3 samples per group
#' calc_power(standardized_effect = 4, n = 3, G = 2)
#' # A power curve over the number of samples per group
#' calc_power(standardized_effect = 4, n = 2:6, G = 2)
#' # Several effect sizes at a fixed design of 5 samples per group, 3 groups
#' calc_power(standardized_effect = c(1, 2, 4), n = 5, G = 3)
#' # From variance parameters: slope difference 3e-6 on a 238 kb genome
#' tau_eff <- compute_tau_eff(tau = 2e-6, sigma = 0.067, bin_size = 5000,
#'                            genome_length = 238080, anchor = 119040)
#' calc_power(3e-6 / tau_eff, n = 5, G = 2)
#' # Consistent with calc_sample_size(): power first reaches the target at n
#' n80 <- calc_sample_size(standardized_effect = 2, G = 2)
#' calc_power(2, c(n80 - 1, n80), G = 2)
#' @export
calc_power <- function(standardized_effect, n, G, alpha = 0.05) {
    if (!is.numeric(standardized_effect) || length(standardized_effect) < 1L ||
        any(!is.finite(standardized_effect)) || any(standardized_effect <= 0)) {
        stop("`standardized_effect` must be positive finite numbers.")
    }
    if (!is.numeric(n) || length(n) < 1L || any(!is.finite(n)) ||
        any(n != as.integer(n)) || any(n < 2)) {
        stop("`n` must be integers of at least 2.")
    }
    .validate_positive_integer(G, "G")
    if (G < 2) stop("`G` must be at least 2.")
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) {
        stop("`alpha` must be a single number strictly between 0 and 1.")
    }
    lx <- length(standardized_effect)
    ln <- length(n)
    if (lx != ln && lx != 1L && ln != 1L) {
        stop("`standardized_effect` and `n` must have the same length, ",
            "or one of them must have length one.")
    }
    as.numeric(.surface_power(standardized_effect, n, G, alpha))
}
