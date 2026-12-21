## Tests for the near-zero coverage diagnostics in utils.R.

test_that(".warn_low_coverage is silent when no bin is near zero", {
    d <- .slope_fake(G = 2, n = 3, seed = 2)
    res <- .collect_warnings(.warn_low_coverage(d))
    expect_length(res$warnings, 0L)
    expect_false(res$value)
})


test_that(".warn_low_coverage warns with the documented class and advice", {
    d <- .lowcov_fake()
    res <- .collect_warnings(.warn_low_coverage(d))
    expect_length(res$warnings, 1L)
    w <- res$warnings[[1]]
    expect_s3_class(w, "cda_low_coverage_warning")
    expect_match(conditionMessage(w), "48 of 800 bins \\(6.0%\\)")
    expect_match(conditionMessage(w), "8 sample\\(s\\)")
    expect_match(conditionMessage(w), "filter_low_coverage_bins\\(\\)")
    expect_match(conditionMessage(w), "`window`")
})


test_that(".warn_low_coverage works from log_norm_cov alone", {
    d <- .lowcov_fake()
    d$norm_cov <- NULL
    res <- .collect_warnings(.warn_low_coverage(d))
    expect_length(res$warnings, 1L)
})


test_that(".warn_low_coverage ignores NA and respects the threshold", {
    d <- .lowcov_fake()
    d$norm_cov[d$norm_cov == 0] <- NA_real_
    expect_length(.collect_warnings(.warn_low_coverage(d))$warnings, 0L)

    ## A higher threshold flags more bins than the default.
    d2 <- .lowcov_fake()
    d2$norm_cov[d2$bin_mid == 10500] <- 0.2
    default <- .collect_warnings(.warn_low_coverage(d2))$warnings[[1]]
    strict <- .collect_warnings(
        .warn_low_coverage(d2, min_norm_cov = 0.5))$warnings[[1]]
    expect_match(conditionMessage(default), "^48 of")
    expect_gt(as.integer(sub(" of.*", "", conditionMessage(strict))), 48L)
})


test_that(".muffle_low_coverage mutes only this warning class", {
    d <- .lowcov_fake()
    res <- .collect_warnings({
        .muffle_low_coverage(.warn_low_coverage(d))
        .muffle_low_coverage(warning("other"))
    })
    expect_length(res$warnings, 1L)
    expect_match(conditionMessage(res$warnings[[1]]), "other")
})
