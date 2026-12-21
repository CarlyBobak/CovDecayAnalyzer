## =========================================================================
## Exploratory run: the one-dimensional centered random-slope structure.
##
## Under median normalization every sample satisfies median(log_norm_cov) = 0,
## and because all samples share one bin grid this forces
##     b0_i = -b1_i * dtilde + (median residual)
## with dtilde common across samples. The per-sample random effects therefore
## occupy a ONE-dimensional subspace, spanned by (d - dtilde). The primary
## model's unstructured 2x2 covariance asks lme4 for three parameters to
## describe a one-parameter object, which is why it so often lands on the
## boundary (rho pinned near -1).
##
## Specifying that subspace directly gives
##     log_norm_cov ~ distance_scaled * group + (0 + distance_centered | sample)
## with distance_centered = distance_scaled - median(distance_scaled).
##
## NOTE this is NOT the M1 comparator in R/analyze_lmm_slope_only.R. That one
## is (0 + distance_scaled | sample), i.e. the random effect pinned at the
## ANCHOR, which is the wrong direction in this geometry. It is included here
## as a separate arm so the two can be told apart.
##
## Question: does the centered 1-D model match the primary test's Type I
## error and power while removing the singular fits?
##
## Usage (from simulations/):
##   Rscript scripts/explore_re_centered1d.R [R] [workers]
## =========================================================================
Sys.setenv(OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1")
args    <- commandArgs(trailingOnly = TRUE)
R_total <- if (length(args) >= 1) as.integer(args[1]) else 1000L
workers <- if (length(args) >= 2) as.integer(args[2]) else
    max(1L, parallel::detectCores() - 2L)
out_dir <- "results/explore/re-centered1d"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/setup.R"); load_sim()

## ---------------------------------------------------------------------
## Cells: G x n x effect, plus arm ratio, plus the two stress families.
## ---------------------------------------------------------------------
cells <- list()
add <- function(...) cells[[length(cells) + 1L]] <<- list(...)

for (G in c(2L, 3L)) for (n in c(2L, 3L, 5L)) for (ds in c(0, 0.5, 1)) {
    add(family = "null_ref", G = G, n = n, Delta_std = ds, anchor_frac = 0.5,
        sc = make_scenario(G = G, n = n, Delta_std = ds))
}
## Arm ratio: anchor off centre. arm_ratio = min/max of the two arm lengths.
for (af in c(0.25, 0.10)) for (ds in c(0, 1)) {
    add(family = sprintf("anchor_frac_%.2f", af), G = 2L, n = 3L,
        Delta_std = ds, anchor_frac = af,
        sc = make_scenario(G = 2L, n = 3L, Delta_std = ds, anchor_frac = af))
}
for (ds in c(0, 1)) {
    add(family = "dropout_0.02_5kb", G = 2L, n = 3L, Delta_std = ds,
        anchor_frac = 0.5,
        sc = make_scenario(G = 2L, n = 3L, Delta_std = ds,
            sens = list(S2 = list(frac = 0.02, run_kb = 5))))
}
for (ds in c(0, 0.5)) {
    add(family = "hetero_sigma0.5", G = 2L, n = 3L, Delta_std = ds,
        anchor_frac = 0.5,
        sc = make_scenario(G = 2L, n = 3L, Delta_std = ds, sigma_atom = 0.5,
            sens = list(S3 = list(sigma_ratio = 2))))
}

## ---------------------------------------------------------------------
## Arms. Each uses the primary model's fixed effects, distance rescaling
## (max -> 10) and Kenward-Roger test; only the random part differs.
## ---------------------------------------------------------------------
.fit_re <- function(data, re_term, centered = FALSE) {
    d <- data[is.finite(data$log_norm_cov) &
        is.finite(data$distance_from_anchor), ]
    d$group <- factor(d$group)
    scale <- max(d$distance_from_anchor) / 10
    d$distance_scaled <- d$distance_from_anchor / scale
    if (centered) {
        d$distance_centered <- d$distance_scaled - stats::median(d$distance_scaled)
    }
    fit <- suppressMessages(lmerTest::lmer(
        stats::as.formula(paste("log_norm_cov ~ distance_scaled * group +",
            re_term)),
        data = d, REML = TRUE,
        control = lme4::lmerControl(check.conv.singular = "ignore",
            check.conv.grad = "ignore", check.conv.hess = "ignore")))
    an <- stats::anova(fit, ddf = "Kenward-Roger")
    i <- grep("distance_scaled:group", rownames(an))
    list(p = an[i, "Pr(>F)"], F = an[i, "F value"],
         df2 = an[i, "DenDF"], singular = lme4::isSingular(fit))
}
fit_diag       <- function(d) .fit_re(d, "(1 | sample) + (0 + distance_scaled | sample)")
fit_slope_only <- function(d) .fit_re(d, "(0 + distance_scaled | sample)")
fit_centered1d <- function(d) .fit_re(d, "(0 + distance_centered | sample)", centered = TRUE)

arms <- function(d) {
    q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)),
        error = function(x) NULL)
    lmm <- q(CovDecayAnalyzer::test_decay_slopes(d))
    dia <- q(fit_diag(d))
    slo <- q(fit_slope_only(d))
    cen <- q(fit_centered1d(d))
    ts  <- q(CovDecayAnalyzer::test_decay_slopes_two_stage(d, variant = "pooled"))
    g <- function(x, f) if (is.null(x)) NA else x[[f]]
    data.frame(
        arm = c("lmm", "lmm_diag", "lmm_slope_only", "lmm_centered1d",
                "two_stage_pooled"),
        p_value = c(g(lmm, "p_value"), g(dia, "p"), g(slo, "p"),
                    g(cen, "p"), g(ts, "p_value")),
        F_stat = c(g(lmm, "F_stat"), g(dia, "F"), g(slo, "F"),
                   g(cen, "F"), g(ts, "F_stat")),
        singular = c(g(lmm, "singular"), g(dia, "singular"),
                     g(slo, "singular"), g(cen, "singular"), NA))
}

## ---------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------
one_rep <- function(cell, rep_id) {
    d <- generate_replicate(cell$sc, rep_id)
    r <- arms(d)
    r$replicate_id <- rep_id; r$family <- cell$family
    r$G <- cell$G; r$n <- cell$n; r$Delta_std <- cell$Delta_std
    r$anchor_frac <- cell$anchor_frac
    r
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
    message(sprintf("[%s] cell %d/%d done: %s G=%d n=%d Delta_std=%g af=%.2f",
        format(Sys.time(), "%H:%M:%S"), ci, length(cells), cell$family,
        cell$G, cell$n, cell$Delta_std, cell$anchor_frac))
    flush.console()
}
rep_df <- do.call(rbind, all_rows)
write.csv(rep_df, file.path(out_dir, "replicates.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Summary, with the paired comparison against the PRIMARY test: the
## difference in rejection rate, and how often the two disagree on the
## reject / do-not-reject decision.
## ---------------------------------------------------------------------
key <- with(rep_df, paste(family, G, n, Delta_std, anchor_frac, sep = "|"))
summ <- do.call(rbind, lapply(split(rep_df, key), function(s) {
    prim <- s[s$arm == "lmm", c("replicate_id", "p_value")]
    do.call(rbind, lapply(split(s, s$arm), function(a) {
        ok <- is.finite(a$p_value)
        rej <- a$p_value[ok] < 0.05
        ci <- binom.test(sum(rej), max(length(rej), 1L))$conf.int
        m <- merge(a[, c("replicate_id", "p_value")], prim,
                   by = "replicate_id", suffixes = c("", "_prim"))
        data.frame(family = a$family[1], G = a$G[1], n = a$n[1],
            Delta_std = a$Delta_std[1], anchor_frac = a$anchor_frac[1],
            arm = a$arm[1],
            metric = ifelse(a$Delta_std[1] == 0, "typeI", "power"),
            n_ok = sum(ok), rate = mean(rej),
            ci_lower = ci[1], ci_upper = ci[2],
            diff_vs_primary = mean((m$p_value < 0.05) -
                                   (m$p_value_prim < 0.05), na.rm = TRUE),
            discordant_vs_primary = mean((m$p_value < 0.05) !=
                                   (m$p_value_prim < 0.05), na.rm = TRUE),
            singular_rate = mean(a$singular, na.rm = TRUE))
    }))
}))
summ <- summ[order(summ$family, summ$G, summ$n, summ$Delta_std,
                   summ$anchor_frac, summ$arm), ]
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
message(sprintf("elapsed: %.1f min", as.numeric(
    difftime(Sys.time(), t_start, units = "mins"))))
