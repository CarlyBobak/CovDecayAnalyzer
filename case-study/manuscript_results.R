## =========================================================================
## Numbers and figures for the case-study section of the manuscript.
##
## Computes every statistic quoted in the case-study section (HCMV, WT and
## F412V virus, DMSO and ganciclovir; Longmire et al. 2026, Proc. Natl.
## Acad. Sci. USA 123(34):e2618057123) and writes the manuscript figures. The LaTeX source
## cites this script's output in its "% verified:" comments.
##
## Usage, from the repository root (needs the case-study data in
## case-study/hcmv_case_study_data/; takes a few minutes):
##   Rscript case-study/manuscript_results.R
##
## Outputs:
##   case-study/results/manuscript/numbers.csv   key, value, note
##   case-study/results/manuscript/*.csv          the tables
##   manuscript/figures/case-*.pdf                the figures
## =========================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
})

args <- commandArgs(trailingOnly = FALSE)
script <- gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]),
    fixed = TRUE)  # Rscript encodes spaces in the path as "~+~"
case_dir <- normalizePath(dirname(script))
pkg_root <- normalizePath(file.path(case_dir, ".."))
data_dir <- file.path(case_dir, "hcmv_case_study_data")
out_dir  <- file.path(case_dir, "results", "manuscript")
fig_dir  <- file.path(pkg_root, "manuscript", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
suppressMessages(devtools::load_all(pkg_root, quiet = TRUE))

nums <- list()
put <- function(key, value, note = "") {
    nums[[length(nums) + 1L]] <<- data.frame(key = key,
        value = format(value, digits = 6, scientific = FALSE, trim = TRUE),
        note = note, stringsAsFactors = FALSE)
    invisible(value)
}
put_sci <- function(key, value, note = "") {
    nums[[length(nums) + 1L]] <<- data.frame(key = key,
        value = formatC(value, format = "e", digits = 3), note = note,
        stringsAsFactors = FALSE)
    invisible(value)
}
save_tab <- function(x, name) write.csv(x, file.path(out_dir, name),
    row.names = FALSE)

## ---- design and data ---------------------------------------------------
manifest <- read.csv(file.path(data_dir, "manifest", "sample_manifest.csv"),
    stringsAsFactors = FALSE)
anchor <- unique(manifest$anchor_position)
glen   <- unique(manifest$genome_length)
win    <- 50000
grp_levels <- c("WT_DMSO", "WT_GCV", "F412V_DMSO", "F412V_GCV")
okabe <- unname(palette.colors(9, "Okabe-Ito"))
grp_cols <- c(WT_DMSO = okabe[7], WT_GCV = okabe[4],
    F412V_DMSO = okabe[3], F412V_GCV = okabe[8])
grp_lab <- c(WT_DMSO = "WT\nDMSO", WT_GCV = "WT\nGCV",
    F412V_DMSO = "F412V\nDMSO", F412V_GCV = "F412V\nGCV")
grp_name <- c(WT_DMSO = "WT DMSO", WT_GCV = "WT GCV",
    F412V_DMSO = "F412V DMSO", F412V_GCV = "F412V GCV")

meta <- data.frame(sample = manifest$sample_id, group = manifest$group,
    coverage_file = file.path(data_dir, manifest$coverage_file),
    stringsAsFactors = FALSE)
cb <- load_all_samples(meta, bin_size = 1000L, genome_length = glen)
cb$group <- factor(cb$group, levels = grp_levels)
cb <- add_distance_from_anchor(cb, anchor, genome_length = glen)
w <- cb[cb$distance_from_anchor <= win, ]
put("n_samples", length(unique(cb$sample)))
put("n_per_group", unique(as.integer(table(manifest$group))))
put("genome_length", glen); put("anchor", anchor)
put("bins_per_sample_all", length(unique(cb$bin)))
put("bins_per_sample_window", length(unique(w$bin)))
put("window_min_norm_cov", min(w$norm_cov), "no near-zero bin in the window")

## ---- coverage near the origin ------------------------------------------
near <- aggregate(norm_cov ~ sample + group, cb[cb$distance_from_anchor <= 5000, ], mean)
far  <- aggregate(norm_cov ~ sample + group,
    cb[cb$distance_from_anchor > 45000 & cb$distance_from_anchor <= win, ], mean)
nf <- merge(near, far, by = c("sample", "group"), suffixes = c("_near", "_far"))
nf$ratio <- nf$norm_cov_near / nf$norm_cov_far
near_tab <- aggregate(cbind(norm_cov_near, norm_cov_far, ratio) ~ group, nf, mean)
save_tab(near_tab, "near-origin-coverage.csv")
for (g in grp_levels) put(paste0("near_far_ratio_", g),
    near_tab$ratio[near_tab$group == g], "mean over samples, <=5 kb vs 45-50 kb")

## ---- windowed per-sample slopes and group tests ------------------------
sl_w <- as.data.frame(fit_decay_slopes(cb, anchor, window = win))
sl_w$group <- factor(sl_w$group, levels = grp_levels)
gm_w <- tapply(sl_w$slope, sl_w$group, mean)
gs_w <- tapply(sl_w$slope, sl_w$group, sd)
for (g in grp_levels) {
    put_sci(paste0("win_slope_mean_", g), gm_w[[g]], "per bp, 0-50 kb")
    put_sci(paste0("win_slope_sd_", g), gs_w[[g]], "between-sample SD")
}
save_tab(data.frame(sample = sl_w$sample, group = sl_w$group,
    slope = sl_w$slope), "windowed-slopes.csv")

lmm_w <- suppressWarnings(test_decay_slopes(cb, anchor, window = win))
ts_w  <- suppressWarnings(test_decay_slopes_two_stage(cb, anchor, window = win))
kw_w  <- suppressWarnings(test_decay_slopes_kw(cb, anchor, window = win,
    variant = "perm_gated", seed = 1L))
put("win_lmm_F", lmm_w$F_stat); put("win_lmm_df1", lmm_w$df1)
put("win_lmm_df2", lmm_w$df2); put_sci("win_lmm_p", lmm_w$p_value)
put("win_lmm_singular", lmm_w$singular)
put("win_ts_F", ts_w$F_stat); put_sci("win_ts_p", ts_w$p_value)
put("win_kw_H", kw_w$statistic); put_sci("win_kw_p", kw_w$p_value)
put("win_kw_method", kw_w$omnibus_method)
put_sci("win_lmm_slope_SE", lmm_w$group_slopes$SE[1], "per bp, emtrends")
put("win_lmm_sigma", lmm_w$sigma_resid, "residual SD, windowed")
put_sci("win_lmm_tau", lmm_w$tau_slope,
    "between-sample slope SD, per bp, windowed")

pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "|")
lp <- as.data.frame(lmm_w$pairwise)
lp$key <- vapply(strsplit(lp$contrast, " - ", fixed = TRUE),
    function(x) pair_key(x[1], x[2]), "")
tp <- as.data.frame(ts_w$pairwise); tp$key <- pair_key(tp$group1, tp$group2)
kp <- as.data.frame(kw_w$pairwise); kp$key <- pair_key(kp$group1, kp$group2)

## Exact two-sided permutation test of the difference in group means of the
## per-sample slopes, BH-adjusted over the six pairs. The statistic of the
## earlier analysis is not stated; this is our reading of it.
perm_pair <- function(x, y) {
    v <- c(x, y); n <- length(x); obs <- mean(x) - mean(y)
    d <- apply(combn(length(v), n), 2, function(i) mean(v[i]) - mean(v[-i]))
    mean(abs(d) >= abs(obs) - 1e-15)
}
perm_table <- function(s) {
    pr <- combn(grp_levels, 2)
    res <- do.call(rbind, lapply(seq_len(ncol(pr)), function(k) {
        a <- s$slope[s$group == pr[1, k]]; b <- s$slope[s$group == pr[2, k]]
        data.frame(g1 = pr[1, k], g2 = pr[2, k], Delta = abs(mean(a) - mean(b)),
            p_perm = perm_pair(a, b))
    }))
    res$p_BH <- p.adjust(res$p_perm, "BH")
    res$key <- pair_key(res$g1, res$g2)
    res
}
pw <- perm_table(sl_w)
pairs_tab <- data.frame(g1 = pw$g1, g2 = pw$g2, Delta_per_bp = pw$Delta,
    lmm_tukey_p = lp$p.value[match(pw$key, lp$key)],
    twostage_holm_p = tp$p_adj[match(pw$key, tp$key)],
    kw_perm_dunn_holm_p = kp$p_adj[match(pw$key, kp$key)],
    perm_BH_p = pw$p_BH)
save_tab(pairs_tab, "windowed-pairwise.csv")
print(pairs_tab)

## ---- recovering the earlier analysis -----------------------------------
build_combined <- function(def_fun) {
    parts <- lapply(seq_len(nrow(manifest)), function(i) {
        d <- fread(file.path(data_dir, manifest$coverage_file[i]),
            select = c("position", "unique_top_cov", "unique_bot_cov",
                "redundant_top_cov", "redundant_bot_cov",
                "raw_redundant_top_cov", "raw_redundant_bot_cov"))
        d[, total_cov := def_fun(d)]
        b <- bin_coverage(d, bin_size = 1000L, genome_length = glen)
        b <- normalize_coverage(b)
        b[, sample := manifest$sample_id[i]]; b[, group := manifest$group[i]]
        b
    })
    out <- tibble::as_tibble(rbindlist(parts))
    out$group <- factor(out$group, levels = grp_levels)
    out
}
defs <- list(
    unique = function(d) d$unique_top_cov + d$unique_bot_cov,
    unique_redundant = function(d) d$unique_top_cov + d$unique_bot_cov +
        d$redundant_top_cov + d$redundant_bot_cov,
    unique_redundant_raw = function(d) d$unique_top_cov + d$unique_bot_cov +
        d$redundant_top_cov + d$redundant_bot_cov + d$raw_redundant_top_cov +
        d$raw_redundant_bot_cov)
## Values read off the axis of Fig 3E of the earlier report (approximate,
## about +/- 0.03e-5; the figure is a low-resolution raster).
readoff <- c(WT_DMSO = -3.77e-5, WT_GCV = -4.34e-5, F412V_DMSO = -3.75e-5,
    F412V_GCV = -3.99e-5)
rec <- do.call(rbind, lapply(names(defs), function(dn) {
    d <- build_combined(defs[[dn]])
    s <- as.data.frame(suppressWarnings(fit_decay_slopes(d, anchor,
        filter_low_coverage = FALSE)))
    s$group <- factor(s$group, levels = grp_levels)
    m <- tapply(s$slope, s$group, mean)
    data.frame(definition = dn, group = grp_levels, mean_slope = as.numeric(m[grp_levels]),
        readoff = as.numeric(readoff[grp_levels]))
}))
rec$diff <- rec$mean_slope - rec$readoff
save_tab(rec, "recovery-allbins-by-definition.csv")
rmse <- tapply(rec$diff^2, rec$definition, function(x) sqrt(mean(x)))
for (dn in names(rmse)) put_sci(paste0("recovery_rmse_", dn), rmse[[dn]],
    "RMSE vs Fig 3E read-off, all-bins fit")
for (r in seq_len(nrow(rec))) if (rec$definition[r] == "unique_redundant")
    put_sci(paste0("recovery_allbins_", rec$group[r]), rec$mean_slope[r],
        "definition unique+redundant, all bins, unfiltered")
sl_all <- as.data.frame(suppressWarnings(fit_decay_slopes(cb, anchor,
    filter_low_coverage = FALSE)))
sl_all$group <- factor(sl_all$group, levels = grp_levels)
pw_all <- perm_table(sl_all)
save_tab(pw_all[, c("g1", "g2", "Delta", "p_perm", "p_BH")],
    "allbins-permutation.csv")
put("allbins_perm_min_p", min(pw_all$p_perm), "exact, 252 relabelings, 2/252")
put("allbins_perm_n_sig", sum(pw_all$p_BH < 0.05), "of 6 pairs, BH < 0.05")
put("allbins_perm_ns_pair", paste(pw_all$g1[pw_all$p_BH >= 0.05],
    pw_all$g2[pw_all$p_BH >= 0.05], collapse = "; "))

## ---- near-zero bins ----------------------------------------------------
flag <- cb$norm_cov < 0.05
put("lowcov_bins", sum(flag)); put("total_bins", nrow(cb))
put("lowcov_pct", 100 * sum(flag) / nrow(cb))
put("lowcov_per_sample_min", min(table(cb$sample[flag])))
put("lowcov_per_sample_max", max(table(cb$sample[flag])))
bin_count <- table(cb$bin_mid[flag])
put("lowcov_distinct_bins", length(bin_count))
put("lowcov_bins_in_all_samples", sum(bin_count == length(unique(cb$sample))))
put("lowcov_log_floor", log(1e-5), "log(0 + epsilon)")
put("lowcov_log_covered_min", min(cb$log_norm_cov[!flag]))
put("lowcov_log_covered_max", max(cb$log_norm_cov[!flag]))
lowpos <- sort(as.numeric(names(bin_count))); put("lowcov_positions", paste(lowpos, collapse = " "))

## filt_lc = FALSE keeps the near-zero bins in the fit. The package filters
## them by default; the "all bins, unfiltered" row exists to show what that
## default prevents, so it has to opt out.
fit_set <- function(d, window = NULL, label, filt_lc = TRUE) {
    l <- suppressWarnings(test_decay_slopes(d, anchor, window = window,
        filter_low_coverage = filt_lc))
    t2 <- suppressWarnings(test_decay_slopes_two_stage(d, anchor, window = window,
        filter_low_coverage = filt_lc))
    s <- as.data.frame(suppressWarnings(fit_decay_slopes(d, anchor, window = window,
        filter_low_coverage = filt_lc)))
    s$group <- factor(s$group, levels = grp_levels)
    m <- tapply(s$slope, s$group, mean)
    list(row = data.frame(analysis = label, lmm_F = l$F_stat, lmm_df1 = l$df1,
            lmm_df2 = l$df2, lmm_p = l$p_value, lmm_singular = l$singular,
            lmm_sigma = stats::sigma(l$model), lmm_slope_SE = l$group_slopes$SE[1],
            ts_F = t2$F_stat, ts_p = t2$p_value,
            WT_DMSO = m[["WT_DMSO"]], WT_GCV = m[["WT_GCV"]],
            F412V_DMSO = m[["F412V_DMSO"]], F412V_GCV = m[["F412V_GCV"]]),
        slopes = s)
}
filt <- filter_low_coverage_bins(cb, quiet = TRUE)
put("filter_removed", attr(filt, "n_removed"))
fs <- list(
    window = fit_set(cb, win, "window 0-50 kb"),
    unfiltered = fit_set(cb, NULL, "all bins, unfiltered", filt_lc = FALSE),
    filtered = fit_set(filt, NULL, "all bins, filtered"))
fit_tab <- do.call(rbind, lapply(fs, `[[`, "row"))
save_tab(fit_tab, "tests-three-analyses.csv")
print(t(fit_tab))
for (k in names(fs)) {
    r <- fs[[k]]$row
    put(paste0(k, "_lmm_F"), r$lmm_F); put(paste0(k, "_lmm_df2"), r$lmm_df2)
    put_sci(paste0(k, "_lmm_p"), r$lmm_p)
    put(paste0(k, "_lmm_sigma"), r$lmm_sigma)
    put_sci(paste0(k, "_lmm_slope_SE"), r$lmm_slope_SE)
    put(paste0(k, "_ts_F"), r$ts_F); put_sci(paste0(k, "_ts_p"), r$ts_p)
    for (g in grp_levels) put_sci(paste0(k, "_slope_", g), r[[g]])
}
## Pseudocount sensitivity of the all-bins and windowed slopes
eps_vals <- c(1e-5, 1e-3, 1e-2, 1e-1, 1)
eps_tab <- do.call(rbind, lapply(eps_vals, function(e) {
    d <- load_all_samples(meta, 1000L, glen, epsilon = e)
    d$group <- factor(d$group, levels = grp_levels)
    do.call(rbind, lapply(c("window", "all bins"), function(f) {
        s <- suppressWarnings(as.data.frame(fit_decay_slopes(d, anchor,
            window = if (f == "window") win else NULL,
            filter_low_coverage = FALSE)))
        m <- tapply(s$slope, factor(s$group, levels = grp_levels), mean)
        data.frame(epsilon = e, fit = f, group = grp_levels, mean_slope = as.numeric(m))
    }))
}))
save_tab(eps_tab, "epsilon-sensitivity.csv")
for (e in eps_vals) for (f in c("window", "all bins")) {
    v <- eps_tab$mean_slope[eps_tab$epsilon == e & eps_tab$fit == f &
        eps_tab$group == "WT_GCV"]
    put_sci(paste0("eps_", f, "_WT_GCV_", format(e, scientific = TRUE)), v)
}
## Residual structure shared across samples (window)
w$res <- NA_real_
for (sm in unique(w$sample)) { i <- w$sample == sm
    w$res[i] <- resid(lm(log_norm_cov ~ distance_from_anchor, data = w[i, ])) }
shared_tab <- do.call(rbind, lapply(grp_levels, function(g) {
    dg <- w[w$group == g, ]; mat <- tapply(dg$res, list(dg$bin, dg$sample), mean)
    n <- ncol(mat); sh <- rowMeans(mat); un <- sweep(mat, 1, sh)
    data.frame(group = g, residual_SD = sd(dg$res), shared_SD = sd(sh),
        sample_specific_SD = sqrt(sum(un^2) / (nrow(mat) * (n - 1))))
}))
save_tab(shared_tab, "shared-residual-structure.csv")
put("shared_SD_min", min(shared_tab$shared_SD)); put("shared_SD_max", max(shared_tab$shared_SD))
put("specific_SD_min", min(shared_tab$sample_specific_SD))
put("specific_SD_max", max(shared_tab$sample_specific_SD))

## ---- planning ----------------------------------------------------------
## The fitted object reports both planning inputs in per-bp units. A tau
## of exactly zero is a boundary estimate, not an error, and compute_tau_eff
## takes it: tau_eff then reduces to the within-sample term sigma/sqrt(Sxx).
tau_hat <- lmm_w$tau_slope
sigma_hat <- lmm_w$sigma_resid
tau_eff <- compute_tau_eff(tau_hat, sigma_hat, 1000L, glen, anchor, win)
tau_eff_emp <- sqrt(mean(tapply(sl_w$slope, sl_w$group, var)))
put_sci("plan_tau_hat", tau_hat,
    if (tau_hat == 0) "at the boundary; tau_eff is the residual term alone"
    else "between-sample slope SD from the windowed fit")
put("plan_sigma", sigma_hat); put_sci("plan_tau_eff_model", tau_eff)
put_sci("plan_tau_eff_empirical", tau_eff_emp, "pooled within-group SD of slopes")
put("plan_tau_eff_ratio", tau_eff / tau_eff_emp)
contr <- data.frame(contrast = c("WT: GCV vs DMSO", "F412V: GCV vs DMSO",
        "GCV: WT vs F412V", "DMSO: WT vs F412V (null)"),
    g1 = c("WT_DMSO", "F412V_DMSO", "F412V_GCV", "WT_DMSO"),
    g2 = c("WT_GCV", "F412V_GCV", "WT_GCV", "F412V_DMSO"),
    stringsAsFactors = FALSE)
contr$Delta <- abs(gm_w[contr$g1] - gm_w[contr$g2])
contr$std_effect <- contr$Delta / tau_eff
save_tab(contr, "planning-contrasts.csv")
for (r in seq_len(nrow(contr))) {
    put_sci(paste0("plan_Delta_", r), contr$Delta[r], contr$contrast[r])
    put(paste0("plan_std_", r), contr$std_effect[r], contr$contrast[r])
}
## Power check on subsets of the real replicates
set.seed(2026)
subsample_reject <- function(g1, g2, n, max_sets = 50) {
    s1 <- manifest$sample_id[manifest$group == g1]
    s2 <- manifest$sample_id[manifest$group == g2]
    c1 <- combn(s1, n, simplify = FALSE); c2 <- combn(s2, n, simplify = FALSE)
    grid <- expand.grid(i = seq_along(c1), j = seq_along(c2))
    if (nrow(grid) > max_sets) grid <- grid[sample(nrow(grid), max_sets), ]
    p <- vapply(seq_len(nrow(grid)), function(k) {
        d <- cb[cb$sample %in% c(c1[[grid$i[k]]], c2[[grid$j[k]]]), ]
        suppressWarnings(test_decay_slopes(d, anchor_position = anchor,
            window = win)$p_value)
    }, numeric(1))
    data.frame(g1 = g1, g2 = g2, n = n, subsets = nrow(grid),
        rejection_rate = mean(p < 0.05))
}
emp <- do.call(rbind, lapply(seq_len(nrow(contr)), function(r)
    do.call(rbind, lapply(2:4, function(n)
        cbind(contrast = contr$contrast[r],
            subsample_reject(contr$g1[r], contr$g2[r], n))))))
emp$std_effect <- contr$std_effect[match(emp$contrast, contr$contrast)]
emp$predicted_power <- calc_power(emp$std_effect, emp$n, G = 2)
save_tab(emp, "power-check-subsets.csv")
print(emp[, c("contrast", "n", "subsets", "predicted_power", "rejection_rate")])
for (r in seq_len(nrow(emp))) put(sprintf("check_%d_n%d_pred", match(emp$contrast[r], contr$contrast), emp$n[r]),
    emp$predicted_power[r])
for (r in seq_len(nrow(emp))) put(sprintf("check_%d_n%d_obs", match(emp$contrast[r], contr$contrast), emp$n[r]),
    emp$rejection_rate[r])
## Grid
delta_grid <- c(0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 8, 11) * 1e-6
grid <- expand.grid(Delta = delta_grid, G = 2:4, power = c(0.8, 0.9))
grid$std_effect <- grid$Delta / tau_eff
grid$n_per_group <- suppressMessages(mapply(function(D, G, pw) suppressWarnings(
    calc_sample_size_from_params(tau_hat, sigma_hat, D, G, 1000L, glen, anchor,
        window = win, target_power = pw, max_n = 50L)),
    grid$Delta, grid$G, grid$power))
save_tab(grid, "sample-size-grid.csv")
sens <- expand.grid(Delta = delta_grid, mult = c(0.5, 1, 1.5, 2))
sens$n_per_group <- mapply(function(D, m) suppressWarnings(
    calc_sample_size(D / (m * tau_eff), 2, 0.8, max_n = 50L)), sens$Delta, sens$mult)
save_tab(sens, "sample-size-sensitivity.csv")

## ---- filter threshold and permutation pattern after filtering ----------
thr_tab <- do.call(rbind, lapply(c(0.001, 0.01, 0.05, 0.1), function(th) {
    d <- filter_low_coverage_bins(cb, min_norm_cov = th, quiet = TRUE)
    l <- suppressWarnings(test_decay_slopes(d, anchor,
        filter_low_coverage = FALSE))
    data.frame(min_norm_cov = th, removed = attr(d, "n_removed"),
        lmm_F = l$F_stat, lmm_p = l$p_value)
}))
save_tab(thr_tab, "filter-threshold.csv")
for (r in seq_len(nrow(thr_tab))) {
    put(paste0("thr_", thr_tab$min_norm_cov[r], "_removed"), thr_tab$removed[r])
    put(paste0("thr_", thr_tab$min_norm_cov[r], "_F"), thr_tab$lmm_F[r])
}
pw_filt <- perm_table(fs$filtered$slopes)
put("filtered_perm_n_sig", sum(pw_filt$p_BH < 0.05), "of 6 pairs, BH < 0.05")
put("filtered_perm_ns_pair", paste(pw_filt$g1[pw_filt$p_BH >= 0.05],
    pw_filt$g2[pw_filt$p_BH >= 0.05], collapse = "; "))

## ---- LaTeX table rows (pasted into the manuscript source) --------------
tex_p <- function(p) {
    ifelse(p >= 0.001, sprintf("%.3f", p), {
        e <- floor(log10(p)); m <- p / 10^e
        sprintf("$%.1f\\times10^{%d}$", m, e) })
}
pn <- c(WT_DMSO = "WT DMSO", WT_GCV = "WT GCV", F412V_DMSO = "F412V DMSO",
    F412V_GCV = "F412V GCV")
rows <- list()
rows$T1_pairwise <- sprintf("%s vs %s & %.2f & %s & %s & %s \\\\",
    pn[pairs_tab$g1], pn[pairs_tab$g2], pairs_tab$Delta_per_bp * 1e6,
    tex_p(pairs_tab$lmm_tukey_p), tex_p(pairs_tab$twostage_holm_p),
    tex_p(pairs_tab$kw_perm_dunn_holm_p))
ro <- readoff[grp_levels]
rows$T2_slopes <- sprintf("%s & %.2f & %.2f & %.2f & %.2f \\\\", pn[grp_levels],
    ro * 1e5, fs$unfiltered$row[, grp_levels] |> unlist() * 1e5,
    fs$filtered$row[, grp_levels] |> unlist() * 1e5,
    fs$window$row[, grp_levels] |> unlist() * 1e5)
rows$T3_tests <- sprintf("%s & %.1f & %s & %.3f & %.1f & %s \\\\",
    c("0--50 kb window", "All bins", "All bins, filtered"),
    fit_tab$lmm_F, tex_p(fit_tab$lmm_p), fit_tab$lmm_sigma, fit_tab$ts_F,
    tex_p(fit_tab$ts_p))
g2 <- function(pw, D) grid$n_per_group[grid$G == 2 & grid$power == pw &
    abs(grid$Delta - D) < 1e-12]
dsel <- c(0.5, 0.75, 1, 1.5, 2, 3, 5, 8) * 1e-6
sg <- function(D, m, pw = 0.8) { v <- suppressWarnings(calc_sample_size(D / (m * tau_eff), 2, pw, max_n = 50L)); ifelse(is.na(v), "$>$50", as.character(v)) }
rows$T4_samplesize <- sprintf("%.2f & %.2f & %s & %s & %s & %s \\\\", dsel * 1e6,
    dsel / tau_eff, vapply(dsel, sg, "", m = 1), vapply(dsel, sg, "", m = 1, pw = 0.9),
    vapply(dsel, sg, "", m = 1.5), vapply(dsel, sg, "", m = 2))
writeLines(unlist(lapply(names(rows), function(k) c(paste0("%% ", k), rows[[k]], ""))),
    file.path(out_dir, "latex-rows.txt"))

write.csv(do.call(rbind, nums), file.path(out_dir, "numbers.csv"), row.names = FALSE)

## ---- figures -----------------------------------------------------------
theme_ms <- theme_minimal(base_size = 10) +
    theme(legend.position = "bottom", legend.title = element_blank(),
        panel.grid.minor = element_blank())
slope_lab <- expression("Decay slope (" * 10^-6 * " per bp)")

## Figure 1: decay curves and per-sample slopes in the 0-50 kb window
pA <- ggplot(w, aes(distance_from_anchor / 1000, norm_cov, colour = group,
        fill = group)) +
    geom_point(alpha = 0.15, size = 0.4) +
    geom_smooth(method = "loess", formula = y ~ x, se = TRUE, alpha = 0.2,
        linewidth = 0.8) +
    scale_colour_manual(values = grp_cols, labels = grp_name) +
    scale_fill_manual(values = grp_cols, labels = grp_name) +
    labs(x = "Distance from oriLyt (kb)", y = "Median-normalized coverage") +
    theme_ms
sl_plot <- sl_w; sl_plot$slope6 <- sl_plot$slope * 1e6
pB <- ggplot(sl_plot, aes(group, slope6, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.55, linewidth = 0.4) +
    geom_point(position = position_jitter(width = 0.1, height = 0), size = 1.1) +
    scale_fill_manual(values = grp_cols) + scale_x_discrete(labels = grp_lab) +
    labs(x = NULL, y = slope_lab) + theme_ms + theme(legend.position = "none")
ggsave(file.path(fig_dir, "case-decay.pdf"),
    (pA + pB + plot_layout(widths = c(1.5, 1)) + plot_annotation(tag_levels = "A")),
    width = 6.5, height = 3.9)

## Figure 2: near-zero bins and what they do to the slopes
cb_plot <- as.data.frame(cb)
pC <- ggplot(cb_plot, aes(distance_from_anchor / 1000, log_norm_cov, colour = group)) +
    annotate("rect", xmin = 0, xmax = win / 1000, ymin = -Inf, ymax = Inf,
        alpha = 0.12) +
    geom_point(alpha = 0.3, size = 0.4) +
    scale_colour_manual(values = grp_cols, labels = grp_name) +
    labs(x = "Distance from oriLyt (kb)", y = expression("log(coverage + " * epsilon * ")")) +
    theme_ms + guides(colour = guide_legend(override.aes = list(alpha = 1, size = 1.5)))
sl3 <- rbind(
    data.frame(analysis = "0-50 kb window", group = fs$window$slopes$group, slope6 = fs$window$slopes$slope * 1e6),
    data.frame(analysis = "All bins", group = fs$unfiltered$slopes$group, slope6 = fs$unfiltered$slopes$slope * 1e6),
    data.frame(analysis = "All bins, filtered", group = fs$filtered$slopes$group, slope6 = fs$filtered$slopes$slope * 1e6))
sl3$analysis <- factor(sl3$analysis, levels = c("0-50 kb window", "All bins", "All bins, filtered"))
pD <- ggplot(sl3, aes(group, slope6, colour = group)) +
    geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.1) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.6, linewidth = 0.3,
        fun.min = mean, fun.max = mean, colour = "black") +
    facet_wrap(~ analysis, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = grp_cols, labels = grp_name) +
    labs(x = NULL, y = slope_lab) + theme_ms + guides(colour = "none") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(fig_dir, "case-near-zero.pdf"),
    ((pC + pD + plot_layout(widths = c(1, 1.5), guides = "collect") +
        plot_annotation(tag_levels = "A")) & theme(legend.position = "bottom")),
    width = 6.5, height = 4.0)

## Figure 3: samples per group needed, by effect size
grid$G_lab <- factor(paste(grid$G, "groups"))
grid$power_lab <- factor(sprintf("%.0f%% power", 100 * grid$power))
obs <- data.frame(Delta = contr$Delta[1:3],
    lab = c("WT GCV vs DMSO", "F412V GCV vs DMSO", "GCV: WT vs F412V"))
pE <- ggplot(grid, aes(Delta * 1e6, n_per_group, colour = G_lab)) +
    geom_vline(data = obs, aes(xintercept = Delta * 1e6), linetype = 2, colour = "grey50", linewidth = 0.3) +
    geom_text(data = obs, aes(x = Delta * 1e6, y = 48, label = lab), inherit.aes = FALSE,
        angle = 90, vjust = -0.4, hjust = 1, size = 2.3, colour = "grey30") +
    geom_line(linewidth = 0.6) + geom_point(size = 1.1) +
    facet_wrap(~ power_lab) +
    scale_x_log10(breaks = c(0.5, 1, 2, 5, 10)) +
    scale_y_continuous(breaks = c(2, 5, 10, 20, 30, 40, 50), limits = c(2, 50)) +
    scale_colour_manual(values = okabe[c(6, 7, 4)]) +
    labs(x = expression("Slope difference to detect, " * Delta * " (" * 10^-6 * " per bp)"),
        y = "Samples per group") + theme_ms
ggsave(file.path(fig_dir, "case-sample-size.pdf"), pE, width = 6.5, height = 3.8)

message("Wrote ", file.path(out_dir, "numbers.csv"), " and figures in ", fig_dir)
