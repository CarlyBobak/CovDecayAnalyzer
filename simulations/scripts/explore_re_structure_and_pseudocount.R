## =========================================================================
## Exploratory run for two questions raised by the 2026-12-14 paper
## critique. Neither is part of the committed Tier 2 study; results land in
## results/explore/ and are labelled exploratory.
##
## D1. Random-effects structure. The paper argues for the unstructured 2x2
##     covariance by comparing it with the slope-only model, which is
##     catastrophic. The structure between them is the diagonal one,
##     (1 | sample) + (0 + d | sample), which keeps both variance
##     components and fixes rho = 0 -- removing the parameter that is
##     estimated at its boundary and is held responsible for the singular
##     fits and the conservativeness. Is it calibrated, and is it less
##     conservative under the stressors that separate the primary test from
##     the pooled two-stage test?
##
## D2. Pseudocount. epsilon = 1e-5 puts a zero-coverage bin about eleven
##     log units below the sample median, a leverage point in every fit it
##     enters. Dropouts in 5 kb runs are the one family where both tests
##     break. Is that a property of the tests or of the transform? Each
##     dropout cell is analyzed three ways: as generated, with
##     epsilon = 1e-2, and with the near-zero bins removed by the package's
##     own filter_low_coverage_bins().
##
## Usage (from simulations/):
##   Rscript scripts/explore_re_structure_and_pseudocount.R [R] [workers]
## =========================================================================
Sys.setenv(OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1")
args    <- commandArgs(trailingOnly = TRUE)
R_total <- if (length(args) >= 1) as.integer(args[1]) else 1000L
workers <- if (length(args) >= 2) as.integer(args[2]) else
    max(1L, parallel::detectCores() - 2L)
out_dir <- "results/explore/re-structure-pseudocount"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/setup.R"); load_sim()

## ---------------------------------------------------------------------
## Cells
## ---------------------------------------------------------------------
cells <- list()
for (G in c(2L, 3L)) for (n in c(2L, 3L, 5L)) {
    cells[[length(cells) + 1L]] <- list(
        family = "null_ref", G = G, n = n, Delta_std = 0,
        sc = make_scenario(G = G, n = n, Delta_std = 0), eps_variants = FALSE)
}
for (ds in c(0, 1)) {
    cells[[length(cells) + 1L]] <- list(
        family = "dropout_0.02_5kb", G = 2L, n = 3L, Delta_std = ds,
        sc = make_scenario(G = 2L, n = 3L, Delta_std = ds,
            sens = list(S2 = list(frac = 0.02, run_kb = 5))),
        eps_variants = TRUE)
}
for (ds in c(0, 0.5)) {
    cells[[length(cells) + 1L]] <- list(
        family = "hetero_sigma0.5", G = 2L, n = 3L, Delta_std = ds,
        sc = make_scenario(G = 2L, n = 3L, Delta_std = ds, sigma_atom = 0.5,
            sens = list(S3 = list(sigma_ratio = 2))),
        eps_variants = FALSE)
}

## ---------------------------------------------------------------------
## Arms
## ---------------------------------------------------------------------
## Diagonal-covariance LMM: same fixed effects, same distance rescaling and
## the same Kenward-Roger test as the primary model, with rho fixed at 0.
## Modelled on R/analyze_lmm_slope_only.R.
fit_lmm_diag <- function(data) {
    d <- data[is.finite(data$log_norm_cov) &
        is.finite(data$distance_from_anchor), ]
    d$group <- factor(d$group)
    scale <- max(d$distance_from_anchor) / 10
    d$distance_scaled <- d$distance_from_anchor / scale
    fit <- suppressMessages(lmerTest::lmer(
        log_norm_cov ~ distance_scaled * group +
            (1 | sample) + (0 + distance_scaled | sample),
        data = d, REML = TRUE,
        control = lme4::lmerControl(check.conv.singular = "ignore",
            check.conv.grad = "ignore", check.conv.hess = "ignore")))
    an <- stats::anova(fit, ddf = "Kenward-Roger")
    i <- grep("distance_scaled:group", rownames(an))
    list(p = an[i, "Pr(>F)"], F = an[i, "F value"],
         singular = lme4::isSingular(fit))
}

arms <- function(d) {
    q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)),
        error = function(x) NULL)
    lmm  <- q(CovDecayAnalyzer::test_decay_slopes(d))
    diag <- q(fit_lmm_diag(d))
    ts   <- q(CovDecayAnalyzer::test_decay_slopes_two_stage(d,
        variant = "pooled"))
    data.frame(
        arm      = c("lmm", "lmm_diag", "two_stage_pooled"),
        p_value  = c(if (is.null(lmm)) NA else lmm$p_value,
                     if (is.null(diag)) NA else diag$p,
                     if (is.null(ts)) NA else ts$p_value),
        F_stat   = c(if (is.null(lmm)) NA else lmm$F_stat,
                     if (is.null(diag)) NA else diag$F,
                     if (is.null(ts)) NA else ts$F_stat),
        singular = c(if (is.null(lmm)) NA else lmm$singular,
                     if (is.null(diag)) NA else diag$singular, NA))
}

## Pseudocount variants, applied to the generated per-bin table.
variants <- function(d, do_eps) {
    out <- list(base = d)
    if (do_eps) {
        d2 <- d; d2$log_norm_cov <- log(d2$norm_cov + 1e-2)
        out[["eps_1e-2"]] <- d2
        out[["filtered"]] <- suppressMessages(
            CovDecayAnalyzer::filter_low_coverage_bins(d))
    }
    out
}

## ---------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------
one_rep <- function(cell, rep_id) {
    d <- generate_replicate(cell$sc, rep_id)
    vs <- variants(d, cell$eps_variants)
    do.call(rbind, lapply(names(vs), function(v) {
        r <- arms(vs[[v]])
        r$variant <- v; r$replicate_id <- rep_id
        r$family <- cell$family; r$G <- cell$G; r$n <- cell$n
        r$Delta_std <- cell$Delta_std
        r
    }))
}

t_start <- Sys.time()
all_rows <- list()
for (ci in seq_along(cells)) {
    cell <- cells[[ci]]
    rows <- parallel::mclapply(seq_len(R_total), function(i) one_rep(cell, i),
        mc.cores = workers)
    bad <- vapply(rows, function(x) !is.data.frame(x), logical(1))
    if (any(bad)) message(sprintf("cell %d: %d replicate(s) failed outright",
        ci, sum(bad)))
    all_rows[[ci]] <- do.call(rbind, rows[!bad])
    message(sprintf("[%s] cell %d/%d done: %s G=%d n=%d Delta_std=%g",
        format(Sys.time(), "%H:%M:%S"), ci, length(cells), cell$family,
        cell$G, cell$n, cell$Delta_std))
}
rep_df <- do.call(rbind, all_rows)
write.csv(rep_df, file.path(out_dir, "replicates.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Summary: rejection rate per cell, arm and variant, with Clopper-Pearson
## intervals, plus the paired difference against the pooled two-stage test.
## ---------------------------------------------------------------------
key <- with(rep_df, paste(family, G, n, Delta_std, variant, sep = "|"))
summ <- do.call(rbind, lapply(split(rep_df, key), function(s) {
    pooled <- s[s$arm == "two_stage_pooled", ]
    do.call(rbind, lapply(split(s, s$arm), function(a) {
        ok <- is.finite(a$p_value)
        rej <- a$p_value[ok] < 0.05
        ci <- binom.test(sum(rej), length(rej))$conf.int
        m <- merge(a[, c("replicate_id", "p_value")],
                   pooled[, c("replicate_id", "p_value")],
                   by = "replicate_id", suffixes = c("", "_pooled"))
        d <- mean((m$p_value < 0.05) - (m$p_value_pooled < 0.05), na.rm = TRUE)
        data.frame(family = a$family[1], G = a$G[1], n = a$n[1],
            Delta_std = a$Delta_std[1], variant = a$variant[1],
            arm = a$arm[1], metric = ifelse(a$Delta_std[1] == 0,
                "typeI", "power"),
            n_ok = sum(ok), rate = mean(rej),
            ci_lower = ci[1], ci_upper = ci[2],
            diff_vs_pooled = d,
            singular_rate = mean(a$singular, na.rm = TRUE))
    }))
}))
summ <- summ[order(summ$family, summ$G, summ$n, summ$Delta_std,
                   summ$variant, summ$arm), ]
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
message(sprintf("elapsed: %.1f min", as.numeric(
    difftime(Sys.time(), t_start, units = "mins"))))
