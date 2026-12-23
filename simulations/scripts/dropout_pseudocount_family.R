## =========================================================================
## Committed sensitivity family: dropouts and the pseudocount.
##
## Promotes the exploratory D2 result of 2026-12-14 (one cell, labelled
## exploratory in the paper) to a characterized family over the whole
## dropout grid. The question is whether the Type I failure under dropouts
## is a property of the two tests or of the log transform, and whether
## filtering near-zero bins before fitting restores calibration.
##
## Each cell is analyzed three ways on identical datasets:
##   base      as generated (epsilon = 1e-5, every bin kept)
##   eps_1e-2  pseudocount raised to 1e-2, every bin kept
##   filtered  epsilon = 1e-5, near-zero bins removed by the package's own
##             filter_low_coverage_bins()
##
## Cells. The 5 kb dropout runs are the family that breaks: frac in
## {0.005, 0.02, 0.05} crossed with G in {2, 3} and n in {3, 5}, at
## Delta_std in {0, 1} (Type I and power). The 1 kb runs at the worst
## fraction are carried as a negative control: a 1 kb run at 5 kb bins
## depletes a fifth of a bin and leaves no bin near zero, so filtering
## should change nothing there. 32 cells, 3 variants each.
##
## Harness. This is the harness of
## scripts/explore_re_structure_and_pseudocount.R, not the targets
## pipeline, because the three variants are preprocessing transforms of one
## generated dataset and the pipeline's arms all run on the generated table
## as-is. The harness was shown to reproduce the committed Tier 2 values
## exactly at overlapping cells; this script re-runs that check and writes
## the comparison to overlap-check.csv.
##
## Usage (from simulations/):
##   Rscript scripts/dropout_pseudocount_family.R [R] [workers]
## Deterministic: each dataset's seed derives from its scenario identifier
## and replicate index, as in the committed pipeline.
## =========================================================================
Sys.setenv(OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
args    <- commandArgs(trailingOnly = TRUE)
R_total <- if (length(args) >= 1) as.integer(args[1]) else 1000L
workers <- if (length(args) >= 2) as.integer(args[2]) else
    max(1L, parallel::detectCores() - 2L)
out_dir <- "results/tier2/sensitivities/dropout-pseudocount"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/setup.R"); load_sim()

## ---------------------------------------------------------------------
## Cells
## ---------------------------------------------------------------------
cells <- list()
add_cell <- function(frac, run_kb, G, n, ds) {
    cells[[length(cells) + 1L]] <<- list(
        family = sprintf("dropout_%g_%dkb", frac, run_kb),
        frac = frac, run_kb = run_kb, G = G, n = n, Delta_std = ds,
        sc = make_scenario(G = G, n = n, Delta_std = ds,
            sens = list(S2 = list(frac = frac, run_kb = run_kb))))
}
for (frac in c(0.005, 0.02, 0.05))
    for (G in c(2L, 3L)) for (n in c(3L, 5L)) for (ds in c(0, 1))
        add_cell(frac, 5L, G, n, ds)
## Negative control: 1 kb runs at the worst fraction.
for (G in c(2L, 3L)) for (n in c(3L, 5L)) for (ds in c(0, 1))
    add_cell(0.05, 1L, G, n, ds)

## ---------------------------------------------------------------------
## Arms: the two tests the paper recommends.
## ---------------------------------------------------------------------
arms <- function(d) {
    q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)),
        error = function(x) NULL)
    lmm <- q(CovDecayAnalyzer::test_decay_slopes(d))
    ts  <- q(CovDecayAnalyzer::test_decay_slopes_two_stage(d,
        variant = "pooled"))
    data.frame(
        arm      = c("lmm", "two_stage_pooled"),
        p_value  = c(if (is.null(lmm)) NA else lmm$p_value,
                     if (is.null(ts))  NA else ts$p_value),
        F_stat   = c(if (is.null(lmm)) NA else lmm$F_stat,
                     if (is.null(ts))  NA else ts$F_stat),
        singular = c(if (is.null(lmm)) NA else lmm$singular, NA))
}

## Preprocessing variants, applied to the generated per-bin table.
variants <- function(d) {
    d2 <- d; d2$log_norm_cov <- log(d2$norm_cov + 1e-2)
    list(base = d, `eps_1e-2` = d2,
        filtered = suppressMessages(
            CovDecayAnalyzer::filter_low_coverage_bins(d)))
}

## ---------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------
one_rep <- function(cell, rep_id) {
    d <- generate_replicate(cell$sc, rep_id)
    vs <- variants(d)
    do.call(rbind, lapply(names(vs), function(v) {
        r <- arms(vs[[v]])
        r$variant <- v; r$replicate_id <- rep_id
        r$family <- cell$family; r$frac <- cell$frac
        r$run_kb <- cell$run_kb; r$G <- cell$G; r$n <- cell$n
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

## ---------------------------------------------------------------------
## Summary: rejection rate per cell, arm and variant, with Clopper-Pearson
## intervals and the paired difference against the pooled two-stage test.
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
        data.frame(family = a$family[1], frac = a$frac[1],
            run_kb = a$run_kb[1], G = a$G[1], n = a$n[1],
            Delta_std = a$Delta_std[1], variant = a$variant[1],
            arm = a$arm[1],
            metric = ifelse(a$Delta_std[1] == 0, "typeI", "power"),
            n_ok = sum(ok), n_datasets = nrow(a), rate = mean(rej),
            ci_lower = ci[1], ci_upper = ci[2],
            diff_vs_pooled = d,
            singular_rate = mean(a$singular, na.rm = TRUE))
    }))
}))
summ <- summ[order(summ$run_kb, summ$frac, summ$G, summ$n, summ$Delta_std,
                   summ$variant, summ$arm), ]
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Overlap check: the `base` variant must reproduce the committed Tier 2
## dropout table at the cells the two runs share.
## ---------------------------------------------------------------------
t2_path <- "results/tier2/sensitivities/tbl-sens-dropout.csv"
if (file.exists(t2_path)) {
    t2 <- read.csv(t2_path, stringsAsFactors = FALSE)
    t2$frac <- as.numeric(sub("_.*$", "", t2$sweep_level))
    t2$run_kb <- as.integer(sub("^.*_", "", t2$sweep_level))
    base <- summ[summ$variant == "base", ]
    cmp <- merge(
        base[, c("frac", "run_kb", "G", "n", "Delta_std", "arm", "metric",
                 "rate")],
        t2[, c("frac", "run_kb", "G", "n_spec", "Delta_std", "arm", "metric",
               "rate")],
        by.x = c("frac", "run_kb", "G", "n", "Delta_std", "arm", "metric"),
        by.y = c("frac", "run_kb", "G", "n_spec", "Delta_std", "arm",
                 "metric"),
        suffixes = c("_here", "_tier2"))
    cmp$abs_diff <- abs(cmp$rate_here - cmp$rate_tier2)
    write.csv(cmp, file.path(out_dir, "overlap-check.csv"), row.names = FALSE)
    message(sprintf("overlap check: %d shared cells, max |difference| = %.4f",
        nrow(cmp), if (nrow(cmp)) max(cmp$abs_diff) else NA_real_))
} else {
    message("overlap check skipped: ", t2_path, " not found")
}

print(summ[summ$metric == "typeI" & summ$arm == "lmm", ], digits = 3,
    row.names = FALSE)
message(sprintf("elapsed: %.1f min", as.numeric(
    difftime(Sys.time(), t_start, units = "mins"))))
