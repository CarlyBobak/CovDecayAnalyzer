## Tests for test_decay_slopes_two_stage() in R/two_stage_tests.R.

test_that("two-stage test returns a valid object (G = 2, clear effect)", {
    d <- .slope_fake(G = 2, n = 5, effect = -1.5e-5, seed = 11)
    res <- test_decay_slopes_two_stage(d, anchor_position = 0)
    expect_s3_class(res, "decay_two_stage")
    expect_true(all(c("method", "statistic", "F_stat", "df1", "df2",
        "p_value", "group_slopes", "pairwise", "sample_slopes", "call") %in%
        names(res)))
    expect_equal(res$n_samples, 10L)
    expect_equal(res$n_groups, 2L)
    expect_equal(nrow(res$group_slopes), 2L)
    expect_equal(res$F_stat, res$statistic^2)
    expect_true(all(res$group_slopes$lower_CL < res$group_slopes$mean_slope))
})

test_that("variant is validated", {
    d <- .slope_fake(seed = 2)
    expect_error(
        test_decay_slopes_two_stage(d, anchor_position = 0, variant = "bogus"),
        "should be one of"
    )
    expect_identical(
        test_decay_slopes_two_stage(d, anchor_position = 0)$variant, "pooled")
})

test_that("null data usually does not reject, clear effect usually does", {
    null_d <- .slope_fake(G = 2, n = 5, effect = 0, seed = 3)
    expect_gt(test_decay_slopes_two_stage(null_d, 0)$p_value, 0.05)
    eff_d <- .slope_fake(G = 2, n = 5, effect = -2e-5, seed = 4)
    expect_lt(test_decay_slopes_two_stage(eff_d, 0)$p_value, 0.05)
})

test_that("a singleton group is rejected with a clear error", {
    d <- .slope_fake(G = 2, n = 4, seed = 5)
    d <- d[!(d$group == "g2" & d$sample != "g2_s1"), ]
    expect_error(test_decay_slopes_two_stage(d, anchor_position = 0),
        "Group 'g2' has only 1 sample")
})

test_that("input problems give clear errors", {
    d <- .slope_fake(seed = 6)
    expect_error(test_decay_slopes_two_stage(as.list(d), 0),
        "must be a data.frame")
    expect_error(test_decay_slopes_two_stage(d[, c("sample", "group")], 0),
        "missing required column")
    expect_error(test_decay_slopes_two_stage(d[d$group == "g1", ], 0),
        "at least two groups")
    expect_error(test_decay_slopes_two_stage(d), "anchor_position")
})

test_that("pairwise contrasts are present for G >= 3 and absent for G = 2", {
    d3 <- .slope_fake(G = 3, n = 4, effect = -1e-5, seed = 7)
    r3 <- test_decay_slopes_two_stage(d3, anchor_position = 0)
    expect_equal(nrow(r3$pairwise), 3L)
    expect_true(all(r3$pairwise$p_adj >= 0 & r3$pairwise$p_adj <= 1))
    expect_named(r3$pairwise, c("group1", "group2", "estimate", "p_adj"))
    r2 <- test_decay_slopes_two_stage(.slope_fake(G = 2, seed = 7), 0)
    expect_null(r2$pairwise)
})

test_that("pooled and Welch differ at G = 2 and coincide at G >= 3", {
    set.seed(8)
    d <- .slope_fake(G = 2, n = 5, effect = -6e-6, seed = 8, slope_sd = 2e-6)
    ## Make group g2 much more variable in slope.
    g2 <- d$group == "g2"
    d$log_norm_cov[g2] <- d$log_norm_cov[g2] +
        rep(rnorm(5, sd = 8e-6), each = 100)[seq_len(sum(g2))] * d$bin_mid[g2]
    pooled <- test_decay_slopes_two_stage(d, 0, variant = "pooled")
    welch <- test_decay_slopes_two_stage(d, 0, variant = "welch")
    expect_false(isTRUE(all.equal(pooled$p_value, welch$p_value)))
    d3 <- .slope_fake(G = 3, n = 4, effect = -1e-5, seed = 9)
    expect_equal(test_decay_slopes_two_stage(d3, 0, "pooled")$p_value,
        test_decay_slopes_two_stage(d3, 0, "welch")$p_value)
})

test_that("window restricts the bins used", {
    d <- .slope_fake(seed = 10)
    full <- test_decay_slopes_two_stage(d, anchor_position = 0)
    win <- test_decay_slopes_two_stage(d, anchor_position = 0, window = 30000)
    expect_lt(win$n_bins, full$n_bins)
})

test_that("print method runs and reports the summary", {
    d3 <- .slope_fake(G = 3, n = 4, effect = -1e-5, seed = 7)
    expect_output(print(test_decay_slopes_two_stage(d3, 0)),
        "Pairwise contrasts")
    expect_output(print(test_decay_slopes_two_stage(.slope_fake(seed = 7), 0)),
        "Summary:")
    res <- test_decay_slopes_two_stage(.slope_fake(seed = 7), 0)
    capture.output(out <- print(res))
    expect_identical(out, res)
})

## ---- agreement with the simulation implementations --------------------

test_that("pooled variant agrees with the simulation's pooled arm", {
    env <- .sim_env()
    skip_if(is.null(env), "simulations/ not available")
    for (cfg in list(c(2, 5, 1), c(3, 4, 1), c(4, 3, 0.5))) {
        sd <- .sim_data(env, cfg[1], cfg[2], cfg[3], replicate_id = 3)
        sim <- env$analyze_two_stage_pooled(sd$data)
        pkg <- test_decay_slopes_two_stage(sd$data, variant = "pooled")
        expect_equal(pkg$p_value, sim$p_value, tolerance = 1e-10)
        expect_equal(pkg$F_stat, sim$F_stat, tolerance = 1e-10)
        expect_equal(pkg$df2, sim$df2, tolerance = 1e-10)
    }
})

test_that("Welch variant agrees with the simulation's two-stage arm", {
    env <- .sim_env()
    skip_if(is.null(env), "simulations/ not available")
    for (cfg in list(c(2, 5, 1), c(2, 3, 0.5), c(3, 4, 1))) {
        sd <- .sim_data(env, cfg[1], cfg[2], cfg[3], replicate_id = 5)
        sim <- env$analyze_two_stage(sd$data)
        pkg <- test_decay_slopes_two_stage(sd$data, variant = "welch")
        expect_equal(pkg$p_value, sim$p_value, tolerance = 1e-10)
        expect_equal(pkg$F_stat, sim$F_stat, tolerance = 1e-10)
    }
})


test_that("two-stage test warns once about near-zero bins", {
    d <- .lowcov_fake()
    res <- .collect_warnings(
        test_decay_slopes_two_stage(d, anchor_position = 0,
            filter_low_coverage = FALSE))
    expect_length(res$warnings, 1L)
    expect_s3_class(res$warnings[[1]], "cda_low_coverage_warning")
    clean <- .collect_warnings(test_decay_slopes_two_stage(
        filter_low_coverage_bins(d, quiet = TRUE), anchor_position = 0))
    expect_length(clean$warnings, 0L)
})
