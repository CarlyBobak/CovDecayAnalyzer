## =========================================================================
## Random-anchor null calibration (methods-writeup session, Option Y).
##
## One cell: G = 2, n = 5, Delta_std = 0, reference nuisance, 5 kb bins.
## For each simulated dataset run the package's `test_decay_significance()`
## with K random anchors (no window, exclude_radius = 0) and record the
## empirical p-value. Under the null the empirical rejection rate at 0.05
## should be about 0.05 if the (k + 1) / (K + 1) convention is calibrated.
##
## Usage (from simulations/):
##   Rscript scripts/random_anchor_null_calibration.R <R> <K> <workers> [batch]
## Resumable: replicate ids already in the output CSV are skipped.
## =========================================================================
Sys.setenv(OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1")
args <- commandArgs(trailingOnly = TRUE)
R_total <- as.integer(args[1]); K <- as.integer(args[2])
workers <- as.integer(args[3]); batch <- if (length(args) >= 4) as.integer(args[4]) else 50L
out_dir <- "results/explore/random-anchor-null-calibration"
out_csv <- file.path(out_dir, "random-anchor-null-replicates.csv")
if (Sys.getenv("CDA_CALIB_OUT") != "") out_csv <- Sys.getenv("CDA_CALIB_OUT")
## Create the output directory if it is missing. write.table() does not create
## intervening directories, so a run into a fresh checkout, or one started
## after the previous output was moved aside, would otherwise do the whole
## computation and then fail on the first batch write.
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)

source("R/setup.R"); load_sim()
sc <- make_scenario(G = 2L, n = 5L, Delta_std = 0)   # reference nuisance, 5 kb

one_rep <- function(rep_id) {
    t0 <- proc.time()[["elapsed"]]
    dat <- generate_replicate(sc, rep_id)
    ## The generator adds `distance_from_anchor` for the true anchor;
    ## test_decay_slopes() would then ignore every random anchor. Drop it.
    dat <- dat[, setdiff(names(dat), "distance_from_anchor")]
    res <- tryCatch(
        test_decay_significance(dat, anchor_position = sc$anchor,
            genome_length = sc$L, n_random = K, exclude_radius = 0,
            seed = derive_seed(paste0(sc$scenario_id, "|null"), rep_id)),
        error = function(e) e)
    if (inherits(res, "error")) {
        return(data.frame(replicate_id = rep_id, status = conditionMessage(res),
            F_obs = NA_real_, anchor_lmm_p = NA_real_, n_null_ok = NA_integer_,
            n_null_failed = NA_integer_, empirical_p = NA_real_,
            null_F_sd = NA_real_, wall_time = proc.time()[["elapsed"]] - t0))
    }
    data.frame(replicate_id = rep_id, status = "ok",
        F_obs = res$anchor_test$F_stat, anchor_lmm_p = res$anchor_test$p_value,
        n_null_ok = length(res$null_F), n_null_failed = res$n_null_failed,
        empirical_p = res$empirical_p, null_F_sd = stats::sd(res$null_F),
        wall_time = proc.time()[["elapsed"]] - t0)
}

done <- if (file.exists(out_csv)) read.csv(out_csv)$replicate_id else integer()
todo <- setdiff(seq_len(R_total), done)
cat("scenario", sc$scenario_id, "| todo", length(todo), "of", R_total,
    "| K =", K, "| workers =", workers, "\n")
for (b in split(todo, ceiling(seq_along(todo) / batch))) {
    rows <- parallel::mclapply(b, one_rep, mc.cores = workers,
        mc.preschedule = FALSE)
    ok <- vapply(rows, is.data.frame, logical(1L))
    if (!all(ok)) cat("batch had", sum(!ok), "worker failures; those reps will be retried on resume\n")
    df <- do.call(rbind, rows[ok])
    write.table(df, out_csv, sep = ",", row.names = FALSE,
        col.names = !file.exists(out_csv), append = file.exists(out_csv))
    cat(format(Sys.time(), "%H:%M:%S"), "done", max(b), "of", R_total, "\n")
}
cat("finished\n")
