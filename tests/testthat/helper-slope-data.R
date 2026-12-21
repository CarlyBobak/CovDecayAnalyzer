## Shared synthetic data and simulation loader for the two-stage and
## Kruskal-Wallis tests.

## Per-sample slopes are drawn around a group mean, so the groups differ
## in decay slope by `effect` (per bp) and samples vary around that.
.slope_fake <- function(G = 2L, n = 5L, effect = 0, seed = 1,
                        slope_sd = 4e-6, noise = 0.15) {
    set.seed(seed)
    bins <- seq(500, 100000, by = 1000)
    out <- list()
    for (g in seq_len(G)) {
        for (i in seq_len(n)) {
            s <- -1e-5 + (g - 1L) * effect + rnorm(1L, sd = slope_sd)
            out[[length(out) + 1L]] <- tibble::tibble(
                sample = sprintf("g%d_s%d", g, i),
                group = paste0("g", g),
                bin_mid = bins,
                ## Centered on the bin midpoint, like a median-normalized
                ## sample, so no covered bin falls near zero coverage.
                log_norm_cov = s * (bins - mean(bins)) +
                    rnorm(length(bins), sd = noise)
            )
        }
    }
    do.call(rbind, out)
}

## Load the simulation arms into a private environment, or NULL when the
## simulations/ directory is not available (for example in a built
## package).
.sim_env <- local({
    cache <- NULL
    function() {
        if (!is.null(cache)) return(cache)
        root <- testthat::test_path("..", "..", "simulations")
        if (!file.exists(file.path(root, "R", "analyze_kw_perm.R"))) {
            return(NULL)
        }
        env <- new.env(parent = globalenv())
        files <- sort(list.files(file.path(root, "R"), pattern = "\\.R$",
            full.names = TRUE))
        for (f in files) sys.source(f, envir = env)
        ## The simulation seeds need a package that may be absent.
        ok <- tryCatch({ env$derive_seed("a", 1L); TRUE },
            error = function(e) FALSE)
        if (!ok) return(NULL)
        cache <<- env
        env
    }
})

## Simulated replicate with its `distance_from_anchor`, exactly as the
## simulation arms receive it.
.sim_data <- function(env, G, n, Delta_std, replicate_id) {
    sc <- env$make_scenario(G = as.integer(G), n = as.integer(n),
        Delta_std = Delta_std)
    list(sc = sc, data = env$generate_replicate(sc, as.integer(replicate_id)))
}


## Synthetic data with structural near-zero bins: the first three and last
## three bins have no coverage in every sample, as for unmappable reference
## regions. The decay is mild enough that no covered bin falls below the
## default 0.05 threshold. Carries both `norm_cov` and `log_norm_cov`.
.lowcov_fake <- function(G = 2L, n = 4L, effect = -5e-6, seed = 21,
                         zero_bins = c(1:3, 98:100)) {
    d <- .slope_fake(G = G, n = n, effect = effect, seed = seed)
    d$norm_cov <- pmax(exp(d$log_norm_cov) - 1e-5, 0)
    low <- d$bin_mid %in% seq(500, 100000, by = 1000)[zero_bins]
    d$norm_cov[low] <- 0
    d$log_norm_cov <- log(d$norm_cov + 1e-5)
    d
}

## Evaluate `expr`, muffling and recording every warning.
.collect_warnings <- function(expr) {
    w <- list()
    val <- withCallingHandlers(expr, warning = function(cond) {
        w[[length(w) + 1L]] <<- cond
        invokeRestart("muffleWarning")
    })
    list(value = val, warnings = w)
}
