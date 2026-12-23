## =========================================================================
## Is near-zero bin filtering safe when there are no dropouts?
##
## The dropout family (scripts/dropout_pseudocount_family.R) shows that
## filtering is free where no bin is near zero: at 1 kb dropout runs the
## filtered and unfiltered analyses agree to the replicate. That control
## does not cover the regime where *genuine decay*, rather than dropout,
## carries the farthest bins below the threshold.
##
## The drop in log coverage from the median bin to the farthest bin at a
## centred anchor is s_ref * L / 2. The filter threshold, 0.05 of the
## sample median, is |log 0.05| = 3.0 log units. So the threshold is
## reachable by decay alone only at the steepest reference slope and the
## longest genome of the study together:
##
##   s_ref = 1.2e-5, L = 500 kb  ->  drop 3.00, far-end coverage 0.050
##   s_ref = 1.2e-5, L = 238 kb  ->  drop 1.43, far-end coverage 0.240
##   s_ref = 6.0e-6, L = 500 kb  ->  drop 1.50, far-end coverage 0.223
##
## This script runs clean cells (no dropout perturbation) across that
## corner, analyzed twice on identical datasets: as generated, and with
## filter_low_coverage_bins() applied. If the two agree, defaulting the
## filter on costs nothing anywhere tested. If they disagree, the filter
## is removing genuine signal and the default needs a guard.
##
## Usage (from simulations/):
##   Rscript scripts/filter_on_clean_data.R [R] [workers]
## =========================================================================
Sys.setenv(OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
args    <- commandArgs(trailingOnly = TRUE)
R_total <- if (length(args) >= 1) as.integer(args[1]) else 1000L
workers <- if (length(args) >= 2) as.integer(args[2]) else
    max(1L, parallel::detectCores() - 2L)
out_dir <- "results/tier2/sensitivities/filter-on-clean"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("R/setup.R"); load_sim()

## Anchor position matters here and the memo of 2026-12-23 first got it
## wrong. Median normalization centres on the median bin, so the drop from
## the median bin to the farthest bin is s_ref * L / 4 at a centred anchor
## (distances span 0..L/2, median L/4) but s_ref * L / 2 at an end anchor
## (distances span 0..L, median L/2). Only the end anchor reaches the
## threshold of 3.0 log units, and only at the steepest slope on the
## longest genome. Both anchor positions are run.
cells <- list()
for (s_ref in c(6e-6, 1.2e-5)) for (L in c(238080, 500000))
    for (af in c(0.5, 0.0))
        for (G in c(2L, 3L)) for (n in c(3L, 5L)) for (ds in c(0, 1))
            cells[[length(cells) + 1L]] <- list(
                s_ref = s_ref, L = L, anchor_frac = af, G = G, n = n,
                Delta_std = ds,
                sc = make_scenario(G = G, n = n, Delta_std = ds,
                    s_ref = s_ref, L = L, anchor_frac = af))

arms <- function(d) {
    q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)),
        error = function(x) NULL)
    lmm <- q(CovDecayAnalyzer::test_decay_slopes(d))
    ts  <- q(CovDecayAnalyzer::test_decay_slopes_two_stage(d,
        variant = "pooled"))
    data.frame(
        arm     = c("lmm", "two_stage_pooled"),
        p_value = c(if (is.null(lmm)) NA else lmm$p_value,
                    if (is.null(ts))  NA else ts$p_value))
}

one_rep <- function(cell, rep_id) {
    d <- generate_replicate(cell$sc, rep_id)
    filt <- suppressMessages(CovDecayAnalyzer::filter_low_coverage_bins(d))
    n_low <- nrow(d) - nrow(filt)
    out <- list()
    for (v in c("base", "filtered")) {
        r <- arms(if (v == "base") d else filt)
        r$variant <- v; r$replicate_id <- rep_id
        r$s_ref <- cell$s_ref; r$L <- cell$L; r$anchor_frac <- cell$anchor_frac
        r$G <- cell$G; r$n <- cell$n
        r$Delta_std <- cell$Delta_std
        r$n_low <- n_low; r$n_bins <- nrow(d)
        out[[v]] <- r
    }
    do.call(rbind, out)
}

t_start <- Sys.time()
all_rows <- list()
for (ci in seq_along(cells)) {
    cell <- cells[[ci]]
    rows <- parallel::mclapply(seq_len(R_total), function(i) one_rep(cell, i),
        mc.cores = workers)
    bad <- vapply(rows, function(x) !is.data.frame(x), logical(1))
    all_rows[[ci]] <- do.call(rbind, rows[!bad])
    message(sprintf("[%s] cell %d/%d: s_ref=%.1e L=%d anchor=%g G=%d n=%d Dstd=%g",
        format(Sys.time(), "%H:%M:%S"), ci, length(cells),
        cell$s_ref, cell$L, cell$anchor_frac, cell$G, cell$n, cell$Delta_std))
}
rep_df <- do.call(rbind, all_rows)

key <- with(rep_df, paste(s_ref, L, anchor_frac, G, n, Delta_std, variant, sep = "|"))
summ <- do.call(rbind, lapply(split(rep_df, key), function(s) {
    base <- s[s$variant == "base", ]
    do.call(rbind, lapply(split(s, s$arm), function(a) {
        ok <- is.finite(a$p_value)
        rej <- a$p_value[ok] < 0.05
        ci <- binom.test(sum(rej), length(rej))$conf.int
        data.frame(s_ref = a$s_ref[1], L = a$L[1],
            anchor_frac = a$anchor_frac[1], G = a$G[1], n = a$n[1],
            Delta_std = a$Delta_std[1], variant = a$variant[1],
            arm = a$arm[1],
            metric = ifelse(a$Delta_std[1] == 0, "typeI", "power"),
            mean_bins_below = mean(a$n_low), mean_bins = mean(a$n_bins),
            n_ok = sum(ok), rate = mean(rej),
            ci_lower = ci[1], ci_upper = ci[2])
    }))
}))
summ <- summ[order(summ$s_ref, summ$L, summ$anchor_frac, summ$G, summ$n,
                   summ$Delta_std, summ$arm, summ$variant), ]
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

## Paired difference, filtered minus base, on identical datasets.
w <- reshape(summ[, c("s_ref","L","anchor_frac","G","n","Delta_std","arm",
                      "metric","variant","rate")],
    idvar = c("s_ref","L","anchor_frac","G","n","Delta_std","arm","metric"),
    timevar = "variant", direction = "wide")
w$diff <- w$rate.filtered - w$rate.base
write.csv(w, file.path(out_dir, "paired-differences.csv"), row.names = FALSE)
message(sprintf("max |filtered - base| = %.4f over %d cell-arms",
    max(abs(w$diff)), nrow(w)))
print(w, digits = 3, row.names = FALSE)
message(sprintf("elapsed: %.1f min", as.numeric(
    difftime(Sys.time(), t_start, units = "mins"))))
