## Tests for the arm_ratio diagnostic in null_distribution.R.

test_that("compute_arm_ratio is 1 at the genome center", {
    expect_equal(compute_arm_ratio(500, 1000), 1)
    expect_equal(compute_arm_ratio(119040, 238080), 1)
})

test_that("compute_arm_ratio is near 0 at the genome ends", {
    expect_equal(compute_arm_ratio(0, 1000), 0)
    expect_equal(compute_arm_ratio(1000, 1000), 0)
    expect_lt(compute_arm_ratio(1, 1000), 0.01)
    expect_lt(compute_arm_ratio(999, 1000), 0.01)
})

test_that("compute_arm_ratio is symmetric and matches the closed form", {
    expect_equal(compute_arm_ratio(250, 1000), 250 / 750)
    expect_equal(compute_arm_ratio(750, 1000), 250 / 750)
})

test_that("compute_arm_ratio with a window uses window-capped arms", {
    ## Anchor at 100 of 1000 with a 200 bp window: left arm 100, right arm 200.
    expect_equal(compute_arm_ratio(100, 1000, window = 200), 0.5)
    ## Without the window the same anchor is far more asymmetric.
    expect_equal(compute_arm_ratio(100, 1000), 100 / 900)
    ## A central anchor with a small window stays symmetric.
    expect_equal(compute_arm_ratio(500, 1000, window = 100), 1)
    ## A window wider than both arms changes nothing.
    expect_equal(compute_arm_ratio(250, 1000, window = 5000), 250 / 750)
})

skip_if_not_installed("lme4")
skip_if_not_installed("lmerTest")
skip_if_not_installed("emmeans")

.arm_fake <- function(seed = 1) {
    set.seed(seed)
    do.call(rbind, lapply(seq_len(8), function(i) {
        tibble::tibble(
            sample = paste0("s", i), group = if (i <= 4) "g1" else "g2",
            bin_mid = seq(500, by = 1000, length.out = 40),
            log_norm_cov = rnorm(40, sd = 0.2)
        )
    }))
}

test_that("test_decay_significance returns arm_ratio", {
    res <- test_decay_significance(.arm_fake(), anchor_position = 20000,
        genome_length = 40000L, n_random = 3L, seed = 1)
    expect_true("arm_ratio" %in% names(res))
    expect_equal(res$arm_ratio, 1)
    expect_output(print(res), "Arm ratio")
})

test_that("test_decay_significance emits the low arm_ratio message below 0.3", {
    ## Anchor 2000 of 40000: arm_ratio = 2000 / 38000 (about 0.053).
    expect_message(
        res <- test_decay_significance(.arm_fake(), anchor_position = 2000,
            genome_length = 40000L, n_random = 3L, seed = 1),
        "arm_ratio = 0.053"
    )
    expect_equal(res$arm_ratio, 2000 / 38000)
})

test_that("test_decay_significance does not emit the message at 0.3 or above", {
    ## Anchor 12000 of 40000: arm_ratio = 12000 / 28000 (about 0.43).
    expect_no_message(
        test_decay_significance(.arm_fake(), anchor_position = 12000,
            genome_length = 40000L, n_random = 3L, seed = 1),
        message = "arm_ratio"
    )
    ## Just above the threshold: 9231 / 30769 is about 0.30001, so no message.
    expect_no_message(
        test_decay_significance(.arm_fake(), anchor_position = 9231,
            genome_length = 40000L, n_random = 3L, seed = 1),
        message = "arm_ratio"
    )
})

test_that("null_distribution_F reports arm_ratio only when an anchor is given", {
    fake <- .arm_fake()
    plain <- null_distribution_F(fake, genome_length = 40000L, n_random = 3L,
        seed = 1)
    expect_null(attr(plain, "arm_ratio"))
    expect_message(
        withA <- null_distribution_F(fake, genome_length = 40000L,
            n_random = 3L, seed = 1, anchor_position = 1000),
        "arm_ratio = 0.026"
    )
    expect_equal(attr(withA, "arm_ratio"), 1000 / 39000)
    expect_equal(as.numeric(withA), as.numeric(plain))
})
