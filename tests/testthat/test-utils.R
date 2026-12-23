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


## -------------------------------------------------------------------------
## .resolve_distance / .infer_anchor
## -------------------------------------------------------------------------

.anchor_fake <- function() {
    data.frame(
        sample = rep(c("a", "b"), each = 4),
        group = rep(c("A", "B"), each = 4),
        bin_mid = rep(c(500, 1500, 2500, 3500), 2),
        log_norm_cov = c(0.2, 0.1, -0.1, -0.2, 0.3, 0.1, -0.2, -0.3)
    )
}

test_that(".resolve_distance computes when the column is absent", {
    d <- .anchor_fake()
    out <- CovDecayAnalyzer:::.resolve_distance(d, 2000)
    expect_equal(out$distance_from_anchor, abs(d$bin_mid - 2000))
})

test_that(".resolve_distance requires an anchor when the column is absent", {
    expect_error(
        CovDecayAnalyzer:::.resolve_distance(.anchor_fake(), NULL),
        "Provide `anchor_position`"
    )
})

test_that(".resolve_distance accepts a column with no anchor named", {
    d <- .anchor_fake()
    d$distance_from_anchor <- abs(d$bin_mid - 2000)
    out <- CovDecayAnalyzer:::.resolve_distance(d, NULL)
    expect_equal(out$distance_from_anchor, d$distance_from_anchor)
})

test_that(".resolve_distance accepts an agreeing anchor", {
    d <- .anchor_fake()
    d$distance_from_anchor <- abs(d$bin_mid - 2000)
    out <- CovDecayAnalyzer:::.resolve_distance(d, 2000)
    expect_equal(out$distance_from_anchor, abs(d$bin_mid - 2000))
})

test_that(".resolve_distance errors on a disagreeing anchor", {
    d <- .anchor_fake()
    d$distance_from_anchor <- abs(d$bin_mid - 2000)
    expect_error(
        CovDecayAnalyzer:::.resolve_distance(d, 1000),
        "disagrees with the `distance_from_anchor` column"
    )
})

test_that(".infer_anchor recovers the anchor on both sides", {
    bm <- c(500, 1500, 2500, 3500)
    ## Anchor inside the range: distances fold, both sides present.
    expect_equal(CovDecayAnalyzer:::.infer_anchor(bm, abs(bm - 2000)), 2000)
    ## Anchor at the origin: one-sided.
    expect_equal(CovDecayAnalyzer:::.infer_anchor(bm, abs(bm - 0)), 0)
    ## Not consistent with any single anchor.
    expect_true(is.na(
        CovDecayAnalyzer:::.infer_anchor(bm, c(1, 2, 3, 99999))))
})

test_that("oriLyt_anchor returns the verified coordinate", {
    expect_equal(oriLyt_anchor("TB40E5_JPK_MS_man"), 140000)
    expect_named(oriLyt_anchor(), "TB40E5_JPK_MS_man")
})

test_that("oriLyt_anchor refuses an unknown reference", {
    expect_error(oriLyt_anchor("Merlin"), "No verified oriLyt coordinate")
    expect_error(oriLyt_anchor(1), "single character string")
})


## -------------------------------------------------------------------------
## .apply_low_coverage / filter_low_coverage default
## -------------------------------------------------------------------------

.lowcov_combined <- function(n_low = 4L, low_samples = "s1") {
    set.seed(42)
    bins <- seq(500, 50000, by = 1000)
    d <- do.call(rbind, lapply(1:6, function(i) {
        data.frame(
            sample = paste0("s", i),
            group = if (i <= 3) "A" else "B",
            bin_mid = bins,
            norm_cov = exp(-1e-5 * bins + stats::rnorm(length(bins), sd = 0.1)),
            stringsAsFactors = FALSE
        )
    }))
    for (sm in low_samples) {
        idx <- which(d$sample == sm)[seq_len(n_low)]
        d$norm_cov[idx] <- 1e-5
    }
    d$log_norm_cov <- log(d$norm_cov)
    d
}

test_that(".apply_low_coverage removes near-zero bins when TRUE", {
    d <- .lowcov_combined()
    expect_message(out <- .apply_low_coverage(d, TRUE), "Removed 4 of")
    expect_equal(nrow(out), nrow(d) - 4L)
    expect_false(any(.low_coverage_flag(out)))
})

test_that(".apply_low_coverage warns but keeps bins when FALSE", {
    d <- .lowcov_combined()
    expect_warning(out <- .apply_low_coverage(d, FALSE),
        class = "cda_low_coverage_warning")
    expect_equal(nrow(out), nrow(d))
})

test_that(".apply_low_coverage is silent when nothing is near zero", {
    d <- .lowcov_combined(n_low = 0L)
    expect_silent(out <- .apply_low_coverage(d, TRUE))
    expect_equal(nrow(out), nrow(d))
})

test_that(".apply_low_coverage warns when it removes a large share", {
    ## Two whole samples: 100 of 300 bins, above the 25% threshold.
    d <- .lowcov_combined(n_low = 50L, low_samples = c("s1", "s2"))
    expect_warning(suppressMessages(.apply_low_coverage(d, TRUE)),
        class = "cda_low_coverage_warning")
})

test_that(".apply_low_coverage validates its flag", {
    expect_error(.apply_low_coverage(.lowcov_combined(), "yes"),
        "must be TRUE or FALSE")
    expect_error(.apply_low_coverage(.lowcov_combined(), NA),
        "must be TRUE or FALSE")
})

test_that("test_decay_slopes filters by default and can be turned off", {
    d <- .lowcov_combined()
    expect_message(filtered <- test_decay_slopes(d, anchor_position = 0),
        "Removed 4 of")
    expect_warning(unfiltered <- test_decay_slopes(d, anchor_position = 0,
        filter_low_coverage = FALSE), class = "cda_low_coverage_warning")
    expect_false(isTRUE(all.equal(filtered$F_stat, unfiltered$F_stat)))
})

test_that("fit_decay_slopes filters by default and can be turned off", {
    d <- .lowcov_combined()
    expect_message(filtered <- fit_decay_slopes(d, anchor_position = 0),
        "Removed 4 of")
    expect_warning(unfiltered <- fit_decay_slopes(d, anchor_position = 0,
        filter_low_coverage = FALSE), class = "cda_low_coverage_warning")
    expect_false(isTRUE(all.equal(filtered$slope[1], unfiltered$slope[1])))
})
