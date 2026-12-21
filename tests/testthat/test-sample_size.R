## Reference cell of the simulation study (PLAN.md 4.1): L = 238,080,
## anchor at 0.5 L, 5 kb bins, s_ref = 6e-6, cv = 1/3 (tau = 2e-6),
## sigma_atom = 0.15 at 1 kb atoms (sigma_bin = 0.15 / sqrt(5) at 5 kb).
sigma_ref <- 0.15 / sqrt(5)
tau_eff_ref <- function(tau = 2e-6) {
    compute_tau_eff(tau, sigma_ref, 5000, 238080, 119040)
}

test_that("compute_tau_eff matches the hand computation", {
    ## Four 1 kb bins on a 4 kb genome, anchor at 0: midpoints 500, 1500,
    ## 2500, 3500; Sxx = 5e6; tau_eff = sqrt(tau^2 + sigma^2 / Sxx).
    expect_message(
        out <- compute_tau_eff(tau = 1e-4, sigma = 0.2, bin_size = 1000,
            genome_length = 4000, anchor = 0),
        "fewer than 40"
    )
    expect_equal(out, sqrt(1e-4^2 + 0.2^2 / 5e6))
    expect_true(is.numeric(out) && length(out) == 1L && out > 0)
})

test_that("compute_tau_eff reproduces the simulation generator's value", {
    ## Value of simulations/R/scenarios.R tau_eff() at the reference cell.
    expect_equal(tau_eff_ref(), 2.0194930669e-06, tolerance = 1e-9)
})

test_that("compute_tau_eff applies the window and counts the last short bin", {
    ## Window of 20 kb around a mid-genome anchor keeps bins with midpoints
    ## within 20 kb of it.
    expect_message(
        w <- compute_tau_eff(2e-6, sigma_ref, 5000, 238080, 119040,
            window = 20000),
        "fewer than 40"
    )
    ## Independent construction: bins [5000 (i - 1) + 1, 5000 i], midpoints
    ## 5000 i - 2499.5, anchor 119040.
    d <- abs(5000 * (1:48) - 2499.5 - 119040)
    d <- d[d <= 20000]
    expect_equal(w, sqrt(2e-6^2 + sigma_ref^2 / sum((d - mean(d))^2)))
    expect_error(
        compute_tau_eff(2e-6, sigma_ref, 5000, 238080, 119040, window = 100),
        "Fewer than 3 bins"
    )
})

test_that("small-support message appears below 40 bins and not above", {
    expect_message(
        compute_tau_eff(2e-6, sigma_ref, 5000, 200000, 100000), NA)
    expect_message(
        compute_tau_eff(2e-6, sigma_ref, 5000, 195000, 97500),
        "overestimates power"
    )
    expect_message(
        compute_tau_eff(2e-6, sigma_ref, 1000, 40000, 20000), NA)
    expect_message(
        compute_tau_eff(2e-6, sigma_ref, 1000, 39000, 19500),
        "optimistic lower bound"
    )
})

test_that("compute_tau_eff validates its inputs", {
    expect_error(compute_tau_eff(-1, 0.1, 5000, 238080, 1000), "tau")
    expect_error(compute_tau_eff(2e-6, 0, 5000, 238080, 1000), "sigma")
    expect_error(compute_tau_eff(2e-6, 0.1, 5000.5, 238080, 1000), "bin_size")
    expect_error(compute_tau_eff(2e-6, 0.1, 5000, 238080, -1), "anchor")
    expect_error(compute_tau_eff(2e-6, 0.1, 5000, 238080, 1000, window = -5),
        "window")
})

test_that("calc_sample_size returns an integer in range or NA with a warning", {
    n <- calc_sample_size(1.5, G = 3)
    expect_type(n, "integer")
    expect_true(n >= 2L && n <= 50L)
    expect_equal(n, 8L)
    expect_warning(
        res <- calc_sample_size(0.1, G = 2, max_n = 10),
        "maximum power achieved is 0\\.0"
    )
    expect_identical(res, NA_integer_)
})

test_that("calc_sample_size is monotone in effect, power target, and alpha", {
    effects <- c(0.6, 0.9, 1.2, 1.8, 2.5)
    ns <- vapply(effects, calc_sample_size, integer(1), G = 2)
    expect_true(all(diff(ns) <= 0))
    expect_true(calc_sample_size(1, 2, target_power = 0.9) >=
        calc_sample_size(1, 2, target_power = 0.8))
    expect_true(calc_sample_size(1, 2, alpha = 0.01) >=
        calc_sample_size(1, 2, alpha = 0.05))
    expect_identical(calc_sample_size(10, 2), 2L)
})

test_that("calc_sample_size validates its inputs", {
    expect_error(calc_sample_size(0, 2), "standardized_effect")
    expect_error(calc_sample_size(1, 1), "at least 2")
    expect_error(calc_sample_size(1, 2, target_power = 1), "target_power")
    expect_error(calc_sample_size(1, 2, alpha = 0), "alpha")
    expect_error(calc_sample_size(1, 2, max_n = 1), "max_n")
})

test_that("surface power at a known point matches the noncentral-F form", {
    x <- 1.5; n <- 5; G <- 2
    ## Read the fitted constants rather than hard-coding them. They are
    ## refit whenever the simulation study is re-run; this test is about
    ## the functional form, not about one particular fit.
    surf <- CovDecayAnalyzer:::fitted_surface
    ncp <- surf$k * n * (G - 1) / G * x^2
    df2 <- G * (n - 1) + surf$df2_adj
    expected <- stats::pf(stats::qf(0.95, G - 1, df2), G - 1, df2,
        ncp = ncp, lower.tail = FALSE)
    expect_equal(CovDecayAnalyzer:::.surface_power(x, n, G, 0.05), expected,
        tolerance = 1e-9)
})

test_that("calculator is consistent across the s_ref collapse-check cells", {
    ## Tier 2 collapse cells hold Delta / tau (not Delta / tau_eff) fixed
    ## across s_ref in {3e-6, 6e-6, 1.2e-5}; standardized effects differ by
    ## up to 0.05, so the predicted n must agree within 1.
    for (ds in c(0.5, 1)) {
        n_by_sref <- vapply(c(3e-6, 6e-6, 1.2e-5), function(s) {
            te <- compute_tau_eff(s / 3, sigma_ref, 5000, 238080, 119040)
            calc_sample_size(ds * s / te, G = 2, target_power = 0.5)
        }, integer(1))
        expect_lte(diff(range(n_by_sref)), 1L)
    }
})

test_that("calc_sample_size_from_params composes the two functions", {
    args <- list(tau = 2e-6, sigma = sigma_ref, bin_size = 5000,
        genome_length = 238080, anchor = 119040)
    for (G in 2:4) {
        direct <- calc_sample_size(3e-6 / do.call(compute_tau_eff, args), G)
        wrapped <- do.call(calc_sample_size_from_params,
            c(args, list(Delta = 3e-6, G = G)))
        expect_identical(wrapped, direct)
    }
    expect_message(
        calc_sample_size_from_params(2e-6, sigma_ref, 3e-6, 2, 5000, 100000,
            50000),
        "fewer than 40"
    )
    ## The note is emitted once, by compute_tau_eff.
    msgs <- character()
    withCallingHandlers(
        calc_sample_size_from_params(2e-6, sigma_ref, 3e-6, 2, 5000, 100000,
            50000),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    expect_length(msgs, 1L)
    expect_error(calc_sample_size_from_params(2e-6, sigma_ref, -1, 2, 5000,
        238080, 119040), "Delta")
})

test_that("regression: reference-cell n for 80% power is within 1 of Tier 2", {
    ## Empirical smallest n for 80% power (LMM, reference nuisance), from
    ## simulations/results/tier2/power/tbl-n-for-80pct.csv; rows are
    ## G, Delta_std, n_for_80pct.
    emp <- data.frame(
        G = rep(2:4, each = 3), Delta_std = rep(c(0.5, 1, 1.5), 3),
        n = c(10, 4, 3, 8, 3, 3, 8, 3, 3))
    te <- tau_eff_ref()
    pred <- mapply(function(G, ds) calc_sample_size(6e-6 * ds / te, G),
        emp$G, emp$Delta_std)
    expect_true(all(abs(pred - emp$n) <= 1))
})


## ---- calc_power() --------------------------------------------------------

test_that("calc_power matches the noncentral-F form at a known point", {
    k <- fitted_surface$k
    a <- fitted_surface$df2_adj
    x <- 2; n <- 4; G <- 3
    df2 <- G * (n - 1) + a
    ncp <- k * n * (G - 1) / G * x^2
    expected <- pf(qf(0.95, G - 1, df2), G - 1, df2, ncp = ncp,
        lower.tail = FALSE)
    expect_equal(calc_power(x, n, G), expected)
    ## Regression value, so a change to the surface constants is noticed.
    ## Refit 2026-12-16 on the re-run Tier 2 power stage (k 0.9715 ->
    ## 0.9696, df2_adj -0.1078 -> -0.0678); the second value moved from
    ## 0.525.
    expect_equal(calc_power(4, 3, 2), 0.940, tolerance = 1e-3)
    expect_equal(calc_power(4, 2, 2), 0.536, tolerance = 1e-3)
})

test_that("calc_power is the inverse partner of calc_sample_size", {
    for (x in c(1, 2, 4, 8)) {
        for (G in 2:4) {
            for (pw in c(0.8, 0.9)) {
                n <- calc_sample_size(x, G, target_power = pw)
                expect_gte(calc_power(x, n, G), pw)
                if (n > 2L) expect_lt(calc_power(x, n - 1L, G), pw)
            }
        }
    }
})

test_that("calc_power is monotone and bounded", {
    expect_true(all(diff(calc_power(3, 2:10, 2)) > 0))
    expect_true(all(diff(calc_power(c(0.5, 1, 2, 4, 8), 4, 2)) > 0))
    expect_gt(calc_power(2, 4, 2, alpha = 0.10), calc_power(2, 4, 2, alpha = 0.05))
    p <- calc_power(c(0.02, 1, 16), 12, 4)
    expect_true(all(p >= 0 & p <= 1))
    ## A vanishing effect has power at (just above) alpha.
    expect_gte(calc_power(1e-6, 5, 2), 0.05 - 1e-9)
    expect_lt(calc_power(1e-6, 5, 2), 0.0501)
})

test_that("calc_power vectorizes over effect and n, and recycles length one", {
    expect_length(calc_power(1:3, 4, 2), 3L)
    expect_length(calc_power(2, 2:6, 2), 5L)
    expect_equal(calc_power(c(1, 2, 4), c(3, 3, 3), 2),
        calc_power(c(1, 2, 4), 3, 2))
    expect_equal(calc_power(c(1, 2), c(3, 5), 2),
        c(calc_power(1, 3, 2), calc_power(2, 5, 2)))
    expect_error(calc_power(1:3, 2:3, 2), "same length")
})

test_that("calc_power validates its inputs", {
    expect_error(calc_power(0, 3, 2), "positive")
    expect_error(calc_power(-1, 3, 2), "positive")
    expect_error(calc_power(NA_real_, 3, 2), "positive")
    expect_error(calc_power("a", 3, 2), "positive")
    expect_error(calc_power(1, 1, 2), "at least 2")
    expect_error(calc_power(1, 2.5, 2), "at least 2")
    expect_error(calc_power(1, 3, 1), "at least 2")
    expect_error(calc_power(1, 3, 2.5), "positive integer")
    expect_error(calc_power(1, 3, 2, alpha = 0), "alpha")
    expect_error(calc_power(1, 3, 2, alpha = c(0.05, 0.1)), "alpha")
})

test_that("calc_power composes with compute_tau_eff", {
    tau_eff <- tau_eff_ref()
    expect_equal(calc_power(3e-6 / tau_eff, 5, 2),
        calc_power(3e-6 / compute_tau_eff(2e-6, sigma_ref, 5000, 238080,
            119040), 5, 2))
})


## ---------------------------------------------------------------------
## Boundary estimates of tau. A pilot fit can return tau = 0 exactly; it
## is an estimate, not a failure, and tau_eff stays positive because the
## within-sample term does not vanish with it.
## ---------------------------------------------------------------------

test_that("compute_tau_eff accepts tau = 0 and reduces to sigma / sqrt(Sxx)", {
    args <- list(sigma = 0.067, bin_size = 5000, genome_length = 238080,
        anchor = 119040)
    te <- suppressMessages(do.call(compute_tau_eff, c(list(tau = 0), args)))

    expect_true(is.finite(te))
    expect_gt(te, 0)

    n_all <- ceiling(args$genome_length / args$bin_size)
    bs <- (seq_len(n_all) - 1) * args$bin_size + 1
    be <- pmin(bs + args$bin_size - 1, args$genome_length)
    d <- abs((bs + be) / 2 - args$anchor)
    expect_equal(te, args$sigma / sqrt(sum((d - mean(d))^2)))
})


test_that("compute_tau_eff explains the tau = 0 boundary", {
    expect_message(
        compute_tau_eff(tau = 0, sigma = 0.067, bin_size = 5000,
            genome_length = 238080, anchor = 119040),
        "boundary estimate"
    )
    ## and says nothing when tau is away from the boundary
    expect_silent(
        compute_tau_eff(tau = 2e-6, sigma = 0.067, bin_size = 5000,
            genome_length = 238080, anchor = 119040)
    )
})


test_that("tau = 0 gives the smallest sample size the design can justify", {
    args <- list(sigma = 0.067, bin_size = 5000, genome_length = 238080,
        anchor = 119040)
    n0 <- suppressMessages(do.call(calc_sample_size_from_params,
        c(list(tau = 0, Delta = 3e-6, G = 2L), args)))
    n1 <- do.call(calc_sample_size_from_params,
        c(list(tau = 2e-6, Delta = 3e-6, G = 2L), args))

    expect_true(is.integer(n0) && n0 >= 2L)
    ## Any real between-sample variation can only raise the requirement.
    expect_lte(n0, n1)
})


test_that("compute_tau_eff still rejects a negative tau", {
    expect_error(
        compute_tau_eff(tau = -1e-6, sigma = 0.067, bin_size = 5000,
            genome_length = 238080, anchor = 119040),
        "non-negative"
    )
    expect_error(
        compute_tau_eff(tau = NA_real_, sigma = 0.067, bin_size = 5000,
            genome_length = 238080, anchor = 119040),
        "non-negative"
    )
})
