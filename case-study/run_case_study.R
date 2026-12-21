## =========================================================================
## HCMV case study: attempt to recover Figure 3D/E of Longmire et al. 2026
## (Proc. Natl. Acad. Sci. USA 123(34):e2618057123) with CovDecayAnalyzer.
##
## Usage (from the package root; do not run from inside the data directory):
##   Rscript case-study/run_case_study.R
##
## Original analysis (manuscript Methods, "Genomic sequencing and
## computational analysis"): total coverage per base, 1000 bp bins (mean),
## per-sample median normalization, absolute distance of bin midpoint from
## oriLyt (140,000), per-sample OLS of log(normalized coverage) on distance,
## pairwise permutation tests on per-sample slopes with BH correction.
## Fig 3D plots the 0-50 kb range with LOESS curves.
##
## Unknowns this script varies:
##   (1) which coverage columns make up "total coverage" (three definitions)
##   (2) whether the slope fit is restricted to the 50 kb window or uses all
##       bins (the Methods do not say)
## The permutation statistic is also unstated; we use the difference in
## group means of per-sample slopes, exact enumeration (choose(10,5) = 252).
## =========================================================================

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = FALSE)
script <- gsub("~+~", " ", sub("^--file=", "", args[grep("^--file=", args)]),
    fixed = TRUE)  # Rscript encodes spaces in the path as "~+~"
case_dir <- normalizePath(dirname(script))
pkg_root <- normalizePath(file.path(case_dir, ".."))
data_dir <- file.path(case_dir, "hcmv_case_study_data")
out_root <- file.path(case_dir, "results")

suppressMessages(devtools::load_all(pkg_root, quiet = TRUE))

manifest <- read.csv(file.path(data_dir, "manifest", "sample_manifest.csv"),
    stringsAsFactors = FALSE)
stopifnot(length(unique(manifest$anchor_position)) == 1L,
    length(unique(manifest$genome_length)) == 1L)
anchor <- manifest$anchor_position[1]
glen <- manifest$genome_length[1]
WINDOW <- 50000
grp_levels <- c("WT_DMSO", "WT_GCV", "F412V_DMSO", "F412V_GCV")
## Okabe-Ito, colorblind-safe
## Okabe-Ito order: black, orange, sky blue, bluish green, yellow, blue,
## vermillion, reddish purple, grey.
okabe <- unname(palette.colors(9, "Okabe-Ito"))
grp_cols <- c(WT_DMSO = okabe[7], WT_GCV = okabe[4],
    F412V_DMSO = okabe[3], F412V_GCV = okabe[8])

## Coverage definitions, in the order requested.
cov_defs <- list(
    def1_unique = function(d) d$unique_top_cov + d$unique_bot_cov,
    def2_unique_redundant = function(d) d$unique_top_cov + d$unique_bot_cov +
        d$redundant_top_cov + d$redundant_bot_cov,
    def3_unique_redundant_raw = function(d) d$unique_top_cov +
        d$unique_bot_cov + d$redundant_top_cov + d$redundant_bot_cov +
        d$raw_redundant_top_cov + d$raw_redundant_bot_cov
)

## Build the `combined` table for one definition, using the package's own
## binning and normalization.
build_combined <- function(def_fun) {
    parts <- lapply(seq_len(nrow(manifest)), function(i) {
        d <- fread(file.path(data_dir, manifest$coverage_file[i]),
            select = c("position", "unique_top_cov", "unique_bot_cov",
                "redundant_top_cov", "redundant_bot_cov",
                "raw_redundant_top_cov", "raw_redundant_bot_cov"))
        d[, total_cov := def_fun(d)]
        b <- bin_coverage(d, bin_size = 1000L, genome_length = glen)
        b <- normalize_coverage(b)
        b[, sample := manifest$sample_id[i]]
        b[, group := manifest$group[i]]
        b
    })
    out <- tibble::as_tibble(rbindlist(parts))
    out$group <- factor(out$group, levels = grp_levels)
    out
}

## Exact two-sided permutation test on the difference in group means.
perm_pair <- function(x, y) {
    v <- c(x, y); n <- length(x)
    obs <- mean(x) - mean(y)
    idx <- combn(length(v), n)
    d <- apply(idx, 2, function(i) mean(v[i]) - mean(v[-i]))
    mean(abs(d) >= abs(obs) - 1e-15)
}

pairwise_perm <- function(slopes) {
    pr <- combn(grp_levels, 2)
    res <- do.call(rbind, lapply(seq_len(ncol(pr)), function(k) {
        a <- slopes$slope[slopes$group == pr[1, k]]
        b <- slopes$slope[slopes$group == pr[2, k]]
        data.frame(group1 = pr[1, k], group2 = pr[2, k],
            mean_diff = mean(a) - mean(b), p_perm = perm_pair(a, b))
    }))
    res$p_BH <- p.adjust(res$p_perm, method = "BH")
    res$stars <- cut(res$p_BH, c(-Inf, 0.001, 0.01, 0.05, Inf),
        labels = c("***", "**", "*", "ns"))
    res
}

stars_txt <- function(p) as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf),
    labels = c("***", "**", "*", "ns")))

summary_rows <- list()

for (def_name in names(cov_defs)) {
    message("=== ", def_name, " ===")
    out_dir <- file.path(out_root, def_name)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    combined <- build_combined(cov_defs[[def_name]])
    combined <- add_distance_from_anchor(combined, anchor, genome_length = glen)

    ## Sanity check: definition 2 must reproduce the package's own loader.
    if (def_name == "def2_unique_redundant") {
        meta <- data.frame(sample = manifest$sample_id, group = manifest$group,
            coverage_file = file.path(data_dir, manifest$coverage_file),
            stringsAsFactors = FALSE)
        ref <- load_all_samples(meta, bin_size = 1000L, genome_length = glen)
        m <- merge(as.data.frame(ref)[, c("sample", "bin", "log_norm_cov")],
            as.data.frame(combined)[, c("sample", "bin", "log_norm_cov")],
            by = c("sample", "bin"))
        stopifnot(nrow(m) == nrow(ref),
            isTRUE(all.equal(m$log_norm_cov.x, m$log_norm_cov.y)))
        message("def2 matches load_all_samples(): OK")
    }

    for (fit_window in c("window50kb", "allbins")) {
        w <- if (fit_window == "window50kb") WINDOW else NULL
        tag <- fit_window
        slopes <- as.data.frame(fit_decay_slopes(combined,
            anchor_position = anchor, window = w))
        slopes$group <- factor(slopes$group, levels = grp_levels)
        write.csv(slopes, file.path(out_dir, paste0("slopes_", tag, ".csv")),
            row.names = FALSE)

        pw <- pairwise_perm(slopes)
        write.csv(pw, file.path(out_dir, paste0("pairwise_perm_BH_", tag,
            ".csv")), row.names = FALSE)

        ## Package tests on the same data.
        lmm <- tryCatch(test_decay_slopes(combined, anchor_position = anchor,
            window = w), error = function(e) e)
        ts <- tryCatch(test_decay_slopes_two_stage(combined,
            anchor_position = anchor, window = w, variant = "pooled"),
            error = function(e) e)
        kw <- tryCatch(test_decay_slopes_kw(combined, anchor_position = anchor,
            window = w, variant = "perm_gated", seed = 1L),
            error = function(e) e)
        sink(file.path(out_dir, paste0("package_tests_", tag, ".txt")))
        cat("## test_decay_slopes (primary LMM, KR)\n"); print(lmm)
        if (!inherits(lmm, "error") && !is.null(lmm$pairwise)) print(lmm$pairwise)
        cat("\n## test_decay_slopes_two_stage (pooled)\n"); print(ts)
        cat("\n## test_decay_slopes_kw (perm_gated, seed = 1)\n"); print(kw)
        sink()

        summary_rows[[length(summary_rows) + 1L]] <- cbind(
            data.frame(definition = def_name, slope_fit = tag),
            aggregate(slope ~ group, slopes, median))

        ## Figure: Fig 3D/E analogue.
        dd <- as.data.frame(combined)
        dd <- dd[dd$distance_from_anchor <= WINDOW, ]
        pD <- ggplot(dd, aes(distance_from_anchor, norm_cov, colour = group,
                fill = group)) +
            geom_point(alpha = 0.25, size = 0.6) +
            geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
                alpha = 0.2) +
            scale_colour_manual(values = grp_cols) +
            scale_fill_manual(values = grp_cols) +
            labs(x = "Distance from oriLyt (bp)",
                y = "Normalized coverage (median normalized)",
                title = paste("D analogue:", def_name)) +
            theme_minimal(base_size = 11)
        pE <- ggplot(slopes, aes(group, slope, fill = group)) +
            geom_boxplot(outlier.shape = NA, alpha = 0.6) +
            geom_point(position = position_jitter(width = 0.08, height = 0),
                size = 1.6) +
            scale_fill_manual(values = grp_cols) +
            labs(x = NULL, y = "Slope (log coverage per bp)",
                title = paste0("E analogue (", tag, "): ",
                    paste(sprintf("%s-%s %s", pw$group1, pw$group2, pw$stars),
                        collapse = "; "))) +
            theme_minimal(base_size = 9) + theme(legend.position = "none")
        ggsave(file.path(out_dir, paste0("fig3D_", tag, ".png")), pD,
            width = 6.5, height = 4, dpi = 200)
        ggsave(file.path(out_dir, paste0("fig3E_", tag, ".png")), pE,
            width = 8, height = 4, dpi = 200)
    }
}

write.csv(do.call(rbind, summary_rows),
    file.path(out_root, "median_slopes_by_definition.csv"), row.names = FALSE)
message("Done. Results in ", out_root)
