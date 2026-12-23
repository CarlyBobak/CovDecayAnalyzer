## Tests for test_decay_slopes_kw() in R/kw_tests.R.

test_that("KW test returns a valid object (G = 3, clear effect)", {
    d <- .slope_fake(G = 3, n = 4, effect = -1.5e-5, seed = 21)
    res <- test_decay_slopes_kw(d, anchor_position = 0)
    expect_s3_class(res, "decay_kw")
    expect_true(all(c("method", "statistic", "df", "p_value", "pairwise",
        "group_slopes", "sample_slopes", "posthoc_run", "call") %in%
        names(res)))
    expect_equal(res$df, 2)
    expect_identical(res$variant, "chisq_ungated")
    expect_equal(nrow(res$group_slopes), 3L)
    expect_true("median_slope" %in% names(res$group_slopes))
})

test_that("variant is validated", {
    d <- .slope_fake(G = 3, n = 4, seed = 22)
    expect_error(
        test_decay_slopes_kw(d, anchor_position = 0, variant = "bogus"),
        "should be one of"
    )
    expect_error(
        test_decay_slopes_kw(d, anchor_position = 0, seed = "a"),
        "seed"
    )
})

test_that("null data usually does not reject, clear effect usually does", {
    null_d <- .slope_fake(G = 3, n = 5, effect = 0, seed = 23)
    expect_gt(test_decay_slopes_kw(null_d, 0)$p_value, 0.05)
    eff_d <- .slope_fake(G = 3, n = 5, effect = -2e-5, seed = 24)
    expect_lt(test_decay_slopes_kw(eff_d, 0)$p_value, 0.05)
    expect_lt(test_decay_slopes_kw(eff_d, 0, variant = "perm_gated",
        seed = 1)$p_value, 0.05)
})

test_that("a singleton group is rejected with a clear error", {
    d <- .slope_fake(G = 3, n = 4, seed = 25)
    d <- d[!(d$group == "g3" & d$sample != "g3_s1"), ]
    expect_error(test_decay_slopes_kw(d, anchor_position = 0),
        "Group 'g3' has only 1 sample")
})

test_that("input problems give clear errors", {
    d <- .slope_fake(G = 3, n = 4, seed = 26)
    expect_error(test_decay_slopes_kw(as.list(d), 0), "must be a data.frame")
    expect_error(test_decay_slopes_kw(d[, c("sample", "group")], 0),
        "missing required column")
    expect_error(test_decay_slopes_kw(d[d$group == "g1", ], 0),
        "at least two groups")
})

test_that("pairwise comparisons are present for G >= 3 and absent for G = 2", {
    r3 <- test_decay_slopes_kw(.slope_fake(G = 3, n = 4, effect = -1.5e-5,
        seed = 27), 0)
    expect_equal(nrow(r3$pairwise), 3L)
    expect_named(r3$pairwise, c("group1", "group2", "p_adj"))
    expect_true(r3$posthoc_run)
    r2 <- test_decay_slopes_kw(.slope_fake(G = 2, n = 5, seed = 27), 0)
    expect_null(r2$pairwise)
    r2p <- test_decay_slopes_kw(.slope_fake(G = 2, n = 5, seed = 27), 0,
        variant = "perm_gated")
    expect_null(r2p$pairwise)
})

test_that("gated variants skip Dunn when the omnibus does not reject", {
    d <- .slope_fake(G = 3, n = 4, effect = 0, seed = 28)
    gated <- test_decay_slopes_kw(d, 0, variant = "chisq_gated")
    ungated <- test_decay_slopes_kw(d, 0, variant = "chisq_ungated")
    expect_gte(gated$p_value, 0.05)
    expect_false(gated$posthoc_run)
    expect_true(all(is.na(gated$pairwise$p_adj)))
    expect_match(gated$note, "not run")
    expect_true(ungated$posthoc_run)
    expect_false(anyNA(ungated$pairwise$p_adj))
    expect_null(ungated$note)
})

test_that("permutation omnibus is exact for small designs and reproducible", {
    d <- .slope_fake(G = 2, n = 4, effect = -2e-5, seed = 29)
    r <- test_decay_slopes_kw(d, 0, variant = "perm_gated")
    expect_identical(r$omnibus_method, "exact_enum")
    ## G = 2, n = 3: 20 assignments, smallest two-sided p is 0.10.
    d3 <- .slope_fake(G = 2, n = 3, effect = -5e-5, seed = 29, slope_sd = 1e-7)
    ## Deliberately steep decay: a few far bins are legitimately below 5%.
    r3 <- .muffle_low_coverage(
        test_decay_slopes_kw(d3, 0, variant = "perm_gated"))
    expect_equal(r3$p_value, 0.1, tolerance = 1e-12)
    ## Random permutations: same seed, same p-value, and RNG state restored.
    dr <- .slope_fake(G = 3, n = 5, effect = -1e-5, seed = 30)
    set.seed(99); before <- runif(1)
    set.seed(99)
    a <- test_decay_slopes_kw(dr, 0, variant = "perm_gated", seed = 5)
    after <- runif(1)
    b <- test_decay_slopes_kw(dr, 0, variant = "perm_gated", seed = 5)
    expect_identical(a$omnibus_method, "random_perm")
    expect_equal(a$p_value, b$p_value)
    expect_equal(before, after)
})

test_that("print method runs and reports the summary", {
    d <- .slope_fake(G = 3, n = 4, effect = -1.5e-5, seed = 27)
    expect_output(print(test_decay_slopes_kw(d, 0)), "Pairwise comparisons")
    expect_output(print(test_decay_slopes_kw(d, 0, "perm_gated")), "Summary:")
    res <- test_decay_slopes_kw(d, 0)
    capture.output(out <- print(res))
    expect_identical(out, res)
    dn <- .slope_fake(G = 3, n = 4, effect = 0, seed = 28)
    expect_output(print(test_decay_slopes_kw(dn, 0, "chisq_gated")), "not run")
})

## ---- agreement with the simulation implementations --------------------

test_that("chisq_ungated agrees with the simulation's chi-square arm", {
    env <- .sim_env()
    skip_if(is.null(env), "simulations/ not available")
    for (cfg in list(c(3, 4, 1), c(4, 3, 0.5), c(3, 6, 0))) {
        sd <- .sim_data(env, cfg[1], cfg[2], cfg[3], replicate_id = 3)
        sim <- env$analyze_kw_chisq(sd$data)
        pkg <- test_decay_slopes_kw(sd$data, variant = "chisq_ungated")
        expect_equal(pkg$p_value, sim$p_value[sim$arm == "kw_chisq"],
            tolerance = 1e-10)
        expect_equal(min(pkg$pairwise$p_adj),
            sim$p_value[sim$arm == "kw_chisq_dunn_ungated"],
            tolerance = 1e-10)
        gated <- test_decay_slopes_kw(sd$data, variant = "chisq_gated")
        sim_gated <- sim$p_value[sim$arm == "kw_chisq_dunn_gated"]
        if (pkg$p_value < 0.05) {
            expect_equal(min(gated$pairwise$p_adj), sim_gated,
                tolerance = 1e-10)
        } else {
            expect_equal(sim_gated, 1)
            expect_true(all(is.na(gated$pairwise$p_adj)))
        }
    }
})

test_that("perm_gated agrees with the simulation's permutation arm", {
    env <- .sim_env()
    skip_if(is.null(env), "simulations/ not available")
    ## (G, n, Delta_std): enumeration for the first two, random draws for
    ## the third (G = 3, n = 5 has 756,756 assignments).
    for (cfg in list(c(3, 4, 1), c(2, 6, 1), c(3, 5, 1))) {
        rep_id <- 3L
        sd <- .sim_data(env, cfg[1], cfg[2], cfg[3], replicate_id = rep_id)
        sim <- env$analyze_kw_perm(sd$data)
        seed <- env$derive_seed(sd$sc$scenario_id, rep_id)
        pkg <- test_decay_slopes_kw(sd$data, variant = "perm_gated",
            seed = seed)
        expect_equal(pkg$omnibus_method,
            if (cfg[2] == 5) "random_perm" else "exact_enum")
        expect_equal(pkg$p_value, sim$p_value[sim$arm == "kw_perm"],
            tolerance = 1e-10)
        if (cfg[1] >= 3 && pkg$p_value < 0.05) {
            expect_equal(min(pkg$pairwise$p_adj),
                sim$p_value[sim$arm == "kw_perm_dunn_perm_gated"],
                tolerance = 1e-10)
        }
    }
})


test_that("KW test warns once about near-zero bins", {
    d <- .lowcov_fake()
    res <- .collect_warnings(
        test_decay_slopes_kw(d, anchor_position = 0, variant = "chisq_ungated",
            filter_low_coverage = FALSE))
    expect_length(res$warnings, 1L)
    expect_s3_class(res$warnings[[1]], "cda_low_coverage_warning")
})
