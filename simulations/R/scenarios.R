## =========================================================================
## Scenario definitions, scenario IDs, seed derivation, and tier grids.
##
## A scenario is the set of *generative* parameters. Bin size is an
## *analysis* choice, so it is not part of the scenario ID: the same
## simulated atoms are analyzed at 5 kb and 1 kb (paired, PLAN.md 2.1).
## A grid row is a scenario plus a bin size.
## =========================================================================

ATOM_SIZE <- 1000L

## Reference values (PLAN.md section 4.1). These are centers of plausible
## ranges, not estimates for any organism.
scenario_defaults <- function() {
    list(
        L            = 238080,
        s_ref        = 6e-6,
        anchor_frac  = 0.5,
        n            = 5L,        # samples per group; scalar or length G
        G            = 2L,
        Delta_std    = 0,         # relative effect: treated slope = s_ref * (1 + Delta_std)
        cv           = 1 / 3,     # slope CV: between-sample SD = s_ref * cv
        sigma_atom   = 0.15,
        depth_median = 200,
        depth_sd_log = 0.4,
        atom_size    = ATOM_SIZE,
        sens         = list()
    )
}

## Fields that define the data-generating process (and so the scenario ID).
.scenario_id_fields <- c("L", "s_ref", "anchor_frac", "n", "G", "Delta_std",
    "cv", "sigma_atom", "depth_median", "depth_sd_log", "atom_size")

make_scenario <- function(..., bin_size = 5000L) {
    args <- list(...)
    sc <- utils::modifyList(scenario_defaults(), args)
    ## s_ref is a scale parameter (PLAN.md 2.2): slopes are s_ref * (1 + ...).
    ## Legacy absolute inputs (per bp) are converted: Delta_std = Delta / s_ref,
    ## cv = tau / s_ref. Absolute `Delta` and `tau` are derived fields.
    ## Exact matching: `args$Delta` would partial-match `Delta_std`.
    if (!is.null(args[["Delta"]])) sc$Delta_std <- args[["Delta"]] / sc$s_ref
    if (!is.null(args[["tau"]])) sc$cv <- args[["tau"]] / sc$s_ref
    sc$Delta <- sc$s_ref * sc$Delta_std
    sc$tau <- sc$s_ref * sc$cv
    sc$G <- as.integer(sc$G)
    sc$n <- as.integer(sc$n)
    if (!length(sc$n) %in% c(1L, sc$G)) {
        stop("`n` must have length 1 or length G.")
    }
    if (any(sc$n < 2L)) {
        stop("Every group needs at least 2 samples.")
    }
    if (sc$G < 2L) {
        stop("`G` must be at least 2.")
    }
    if (sc$anchor_frac < 0 || sc$anchor_frac > 1) {
        stop("`anchor_frac` must be in [0, 1].")
    }
    sc$bin_size <- as.integer(bin_size)
    if (sc$bin_size %% sc$atom_size != 0L) {
        stop("`bin_size` must be a multiple of the atom size.")
    }
    sc$anchor <- sc$anchor_frac * sc$L
    sc$scenario_id <- scenario_id(sc)
    ## Seed ID: the ID of the same scenario without sensitivity modifiers.
    ## Sensitivity datasets share their baseline random draws with the
    ## baseline scenario (PLAN.md 2.3), so paired deltas are possible. Equal
    ## to `scenario_id` whenever `sens` is empty, so baseline seeds are
    ## unchanged.
    base <- sc
    base$sens <- list()
    sc$seed_id <- scenario_id(base)
    class(sc) <- c("cda_scenario", "list")
    sc
}

scenario_id <- function(sc) {
    parts <- vapply(.scenario_id_fields, function(f) {
        paste0(f, "=", paste(format(sc[[f]], digits = 15, trim = TRUE),
            collapse = ","))
    }, character(1L))
    sens <- if (length(sc$sens)) paste(deparse(sc$sens), collapse = "") else ""
    key <- paste(c(parts, paste0("sens=", sens)), collapse = ";")
    paste0("sc", substr(digest::digest(key, algo = "md5", serialize = FALSE),
        1L, 10L))
}

## Seed from a hash of (scenario_id, replicate_id): any replicate is
## regenerable alone, and adding replicates never disturbs existing ones.
derive_seed <- function(scenario_id, replicate_id) {
    h <- digest::digest(paste(scenario_id, replicate_id, sep = "|"),
        algo = "xxhash32", serialize = FALSE)
    max(1L, strtoi(substr(h, 2L, 8L), base = 16L))
}

## Run `expr` under a fixed seed and restore the caller's RNG state, so a
## replicate never perturbs (or depends on) the global stream.
with_seed <- function(seed, expr) {
    has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if (has_seed) get(".Random.seed", envir = globalenv()) else NULL
    on.exit({
        if (is.null(old)) {
            if (exists(".Random.seed", envir = globalenv(),
                inherits = FALSE)) {
                rm(".Random.seed", envir = globalenv())
            }
        } else {
            assign(".Random.seed", old, envir = globalenv())
        }
    })
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
        sample.kind = "Rejection")
    force(expr)
}

## Q9 group-effect pattern: one group differs from the shared reference.
## G = 2: (0, Delta); G = 3: (0, 0, Delta); G = 4: (0, 0, 0, Delta).
group_deltas <- function(G, Delta) {
    c(rep(0, G - 1L), Delta)
}

n_per_group <- function(sc) {
    if (length(sc$n) == 1L) rep(sc$n, sc$G) else sc$n
}

## Effective between-sample slope SD (PLAN.md 2.5), per bp:
## sqrt(tau^2 + sigma_bin^2 / Sxx), Sxx over the bin distances of a sample.
tau_eff <- function(sc, bin_size = sc$bin_size) {
    geo <- bin_geometry(sc$L, bin_size)
    d <- abs(geo$bin_mid - sc$anchor)
    sxx <- sum((d - mean(d))^2)
    sigma_bin <- sc$sigma_atom / sqrt(bin_size / sc$atom_size)
    sqrt(sc$tau^2 + sigma_bin^2 / sxx)
}

## Scenario (as list) from one grid row.
scenario_from_row <- function(row) {
    row <- as.list(row)
    args <- row[intersect(names(row), c(.scenario_id_fields, "bin_size"))]
    args$atom_size <- NULL
    ## Unbalanced designs and sensitivity modifiers travel as strings.
    if (!is.null(row$n_spec) && !is.na(row$n_spec) && nzchar(row$n_spec)) {
        args$n <- as.integer(strsplit(row$n_spec, ",", fixed = TRUE)[[1L]])
    }
    if (!is.null(row$sens_spec) && !is.na(row$sens_spec) &&
        nzchar(row$sens_spec)) {
        args$sens <- eval(parse(text = row$sens_spec))
    }
    do.call(make_scenario, args)
}

scenario_to_row <- function(sc) {
    tibble::tibble(
        scenario_id  = sc$scenario_id,
        L            = sc$L,
        s_ref        = sc$s_ref,
        anchor_frac  = sc$anchor_frac,
        n            = sc$n[1L],
        G            = sc$G,
        Delta_std    = sc$Delta_std,
        cv           = sc$cv,
        Delta        = sc$Delta,
        tau          = sc$tau,
        sigma_atom   = sc$sigma_atom,
        depth_median = sc$depth_median,
        depth_sd_log = sc$depth_sd_log,
        bin_size     = sc$bin_size,
        tau_eff      = tau_eff(sc),
        delta_std    = sc$Delta / tau_eff(sc),  # Delta / tau_eff, not Delta_std
        seed_id      = sc$seed_id,
        n_spec       = paste(sc$n, collapse = ","),  # full n (length G if unbalanced)
        sens_spec    = if (length(sc$sens)) paste(deparse(sc$sens),
            collapse = "") else ""
    )
}

## One row per scenario x bin size from a list of make_scenario() calls.
rows_to_grid <- function(scs) {
    do.call(rbind, lapply(scs, scenario_to_row))
}

## One row per (scenario, bin size, batch) with the replicate range.
expand_batches <- function(grid, R, batch_size = 100L) {
    out <- lapply(seq_len(nrow(grid)), function(i) {
        ## A `reps` column in the grid overrides R for that row.
        R_i <- if ("reps" %in% names(grid)) grid$reps[i] else R
        starts <- seq.int(1L, R_i, by = batch_size)
        tibble::tibble(
            grid[rep(i, length(starts)), ],
            batch_id  = seq_along(starts),
            rep_start = starts,
            rep_end   = pmin(starts + batch_size - 1L, R_i)
        )
    })
    do.call(rbind, out)
}

## ---------------------------------------------------------------------
## Tier grids. Only the pilot is defined in A2-1; later tiers are built in
## A2-2 onward (PLAN.md 4.2).
## ---------------------------------------------------------------------

## Tier 0 pilot cells. `purposes` tags which pilot measurements a cell
## feeds; a cell can feed several.
pilot_grid <- function() {
    cells <- list()
    add <- function(purpose, ...) {
        sc <- make_scenario(...)
        cells[[length(cells) + 1L]] <<- list(sc = sc, purpose = purpose)
    }

    ## Timing: smallest design, largest design at 5 kb, and the largest
    ## realistic design at 1 kb.
    add("timing_small", L = 50000, G = 2L, n = 2L, bin_size = 5000L)
    add("timing_large", L = 500000, G = 4L, n = 10L, bin_size = 5000L)
    add("timing_large_1kb", L = 500000, G = 4L, n = 10L, bin_size = 1000L)

    ## Singular and failure rates under the baseline null, reference
    ## geometry, n x G.
    for (G in 2:4) {
        for (n in c(2L, 3L, 5L, 10L)) {
            add("null", G = G, n = n)
        }
    }

    ## M3 preliminary: Type I at three anchor positions.
    for (a in c(0.1, 0.5, 0.9)) {
        add("m3", G = 2L, n = 5L, anchor_frac = a)
    }

    ## Collapse sanity (PLAN.md 2.5), n = 5, G = 2. Pair A varies s_ref,
    ## which does not enter tau_eff in this generator (ratio 1). Pair B
    ## varies tau, which changes tau_eff by a known factor, and rescales
    ## Delta to hold Delta / tau_eff matched.
    ref <- make_scenario(G = 2L, n = 5L)
    deltas_a <- c(3e-6, 4.5e-6)
    for (d in deltas_a) {
        add("collapse_ref", G = 2L, n = 5L, Delta = d)
        add("collapse_sref", G = 2L, n = 5L, Delta = d, s_ref = 1.2e-5)
        tb <- make_scenario(G = 2L, n = 5L, tau = 1e-6)
        d_b <- d * tau_eff(tb) / tau_eff(ref)
        add("collapse_tau", G = 2L, n = 5L, Delta = d_b, tau = 1e-6)
    }

    grid <- rows_to_grid(lapply(cells, `[[`, "sc"))
    grid$purposes <- vapply(cells, `[[`, character(1L), "purpose")
    keep <- !duplicated(grid[c("scenario_id", "bin_size")])
    dup_tags <- tapply(grid$purposes, paste(grid$scenario_id, grid$bin_size),
        function(x) paste(unique(x), collapse = ";"))
    grid <- grid[keep, ]
    grid$purposes <- unname(dup_tags[paste(grid$scenario_id, grid$bin_size)])
    grid
}

## Tier 1 exploratory grid (A2-2; PLAN.md 4.2, scoped by the A2-2 prompt).
## Reference nuisance: L = 238,080, s_ref = 6e-6, anchor 0.5 L, cv = 1/3,
## sigma_atom = 0.15, 5 kb bins.
##   factorial: n {2,3,5,10} x G {2,3,4} x Delta_std {0, 0.5, 1, 1.5}  (48)
##   sweeps (one at a time, n {3,5}, G = 2, Delta_std {0, 1}): cv, sigma_atom,
##     L, s_ref, anchor fraction, and bin size (1 kb on the reference
##     datasets: same scenario ID, so paired with the 5 kb reference cells).
##   collapse_extra: cv-sweep cells at Delta_std matched to the reference
##     Delta_std / cv = 3 (cv 1/6 -> 0.5; cv 2/3 -> 2), n {3,5}, G = 2, so the
##     collapse check has matched-ratio cells along the cv axis.
## `family`, `sweep_factor`, `sweep_level` tag each row.
explore_grid <- function() {
    cells <- list()
    add <- function(family, factor, level, bin_size = 5000L, ...) {
        sc <- make_scenario(..., bin_size = bin_size)
        row <- scenario_to_row(sc)
        row$family <- family
        row$sweep_factor <- factor
        row$sweep_level <- as.character(level)
        cells[[length(cells) + 1L]] <<- row
    }
    for (n in c(2L, 3L, 5L, 10L)) for (G in 2:4) {
        for (d in c(0, 0.5, 1, 1.5)) {
            add("factorial", "reference", "reference", n = n, G = G,
                Delta_std = d)
        }
    }
    sweeps <- list(
        cv = c(1 / 6, 2 / 3),
        sigma_atom = c(0.05, 0.30, 0.50),
        L = c(50000, 100000, 500000),
        s_ref = c(3e-6, 1.2e-5),
        anchor_frac = c(0.1, 0.25, 0.75, 0.9)
    )
    for (f in names(sweeps)) for (lv in sweeps[[f]]) {
        for (n in c(3L, 5L)) for (d in c(0, 1)) {
            args <- list(family = "sweep", factor = f, level = lv, n = n,
                G = 2L, Delta_std = d)
            args[[f]] <- lv
            do.call(add, args)
        }
    }
    for (n in c(3L, 5L)) for (d in c(0, 1)) {
        add("sweep", "bin_size", 1000, bin_size = 1000L, n = n, G = 2L,
            Delta_std = d)
    }
    for (n in c(3L, 5L)) {
        add("collapse_extra", "cv", 1 / 6, n = n, G = 2L, Delta_std = 0.5,
            cv = 1 / 6)
        add("collapse_extra", "cv", 2 / 3, n = n, G = 2L, Delta_std = 2,
            cv = 2 / 3)
    }
    grid <- do.call(rbind, cells)
    stopifnot(!anyDuplicated(grid[c("scenario_id", "bin_size")]))
    grid
}

## A2-3 grid: three targeted high-R cells, validation cells for the two new
## arm variants, and the 1 kb paired cells. `reps` is replicates per row.
## Replicate IDs start at 1, so replicates 1 to 200 reuse the Tier 1 datasets
## of the same scenario (same seeds); 1 kb rows share the 5 kb scenario ID.
##   anchor_025     anchor 0.25 L, G = 2, n = 5, Delta_std 0, R = 5000
##   one_kb         bin 1 kb, G = 2, n = 5, Delta_std {0, .5, 1, 1.5}, R = 1000
##   slope_only     reference, G = 2, n = 5, Delta_std 0, R = 5000
##   dunn_perm      reference, G = 3, n = 5, Delta_std {0, 1}, R = 500
##   pooled         reference, G = 2 n {5}; G = 3 n 5 (Delta_std {0, 1}), R = 500
##   pooled_extra   G = 2, n {2, 3}, Delta_std {0, 1}, R = 500 (added: where
##                  Welch and pooled differ)
## Rows that coincide (same scenario and bin) are merged, keeping the larger R
## and joining the family labels.
a23_grid <- function() {
    cells <- list()
    add <- function(family, reps, bin_size = 5000L, ...) {
        sc <- make_scenario(..., bin_size = bin_size)
        row <- scenario_to_row(sc)
        row$family <- family
        row$reps <- as.integer(reps)
        cells[[length(cells) + 1L]] <<- row
    }
    add("anchor_025", 5000L, anchor_frac = 0.25, n = 5L, G = 2L, Delta_std = 0)
    for (d in c(0, 0.5, 1, 1.5)) {
        add("one_kb", 1000L, bin_size = 1000L, n = 5L, G = 2L, Delta_std = d)
    }
    add("slope_only", 5000L, n = 5L, G = 2L, Delta_std = 0)
    for (d in c(0, 1)) add("dunn_perm", 500L, n = 5L, G = 3L, Delta_std = d)
    for (G in 2:3) for (d in c(0, 1)) {
        add("pooled", 500L, n = 5L, G = G, Delta_std = d)
    }
    for (n in c(2L, 3L)) for (d in c(0, 1)) {
        add("pooled_extra", 500L, n = n, G = 2L, Delta_std = d)
    }
    grid <- do.call(rbind, cells)
    key <- paste(grid$scenario_id, grid$bin_size)
    out <- lapply(split(seq_len(nrow(grid)), key), function(ix) {
        r <- grid[ix[which.max(grid$reps[ix])], ]
        r$family <- paste(unique(grid$family[ix]), collapse = ";")
        r$reps <- max(grid$reps[ix])
        r
    })
    grid <- do.call(rbind, unname(out))
    grid[order(grid$family, grid$n, grid$G, grid$Delta_std), ]
}

## ---------------------------------------------------------------------
## A2-4 (Tier 2) grids. Each row carries `family`, `sweep_factor`,
## `sweep_level` (labels for the summaries) and `reps`. Reference nuisance
## everywhere unless stated: cv = 1/3, sigma_atom = 0.15, L = 238,080,
## s_ref = 6e-6, anchor 0.5 L, 5 kb bins.
## ---------------------------------------------------------------------

.a24_row <- function(family, factor, level, reps, ..., bin_size = 5000L) {
    sc <- make_scenario(..., bin_size = bin_size)
    row <- scenario_to_row(sc)
    row$family <- family
    row$sweep_factor <- factor
    row$sweep_level <- as.character(level)
    row$reps <- as.integer(reps)
    row
}

.a24_finish <- function(cells) {
    grid <- do.call(rbind, cells)
    stopifnot(!anyDuplicated(grid[c("scenario_id", "bin_size")]))
    grid
}

## Stage 1: Type I. Global null over n x G (21 cells); partial nulls
## (last group Delta_std = 1) at G in {3, 4}, n in {3, 5, 10} (6 cells).
a24_typeI_grid <- function(R = 5000L) {
    cells <- list()
    for (G in 2:4) for (n in c(2L, 3L, 4L, 5L, 6L, 8L, 10L)) {
        cells[[length(cells) + 1L]] <- .a24_row("typeI_null", "reference",
            "reference", R, n = n, G = G, Delta_std = 0)
    }
    for (G in 3:4) for (n in c(3L, 5L, 10L)) {
        cells[[length(cells) + 1L]] <- .a24_row("typeI_partial", "reference",
            "partial_null", R, n = n, G = G, Delta_std = 1)
    }
    .a24_finish(cells)
}

## Surface design: `npts` Sobol points over n in 2:12, G in {2, 3, 4},
## Delta_std in (0, 2), cv in (0.1, 0.5), sigma_atom in (0.05, 0.5), L in
## (50 kb, 500 kb), anchor fraction in (0.1, 0.9). Continuous values are
## rounded so scenario IDs are stable.
a24_surface_points <- function(npts = 400L) {
    u <- sobol_points(npts, 7L)
    data.frame(
        point = seq_len(npts),
        n = 2L + as.integer(floor(u[, 1L] * 11)),
        G = 2L + as.integer(floor(u[, 2L] * 3)),
        Delta_std = round(u[, 3L] * 2, 4),
        cv = round(0.1 + u[, 4L] * 0.4, 4),
        sigma_atom = round(0.05 + u[, 5L] * 0.45, 4),
        L = round((50000 + u[, 6L] * 450000) / 1000) * 1000,
        anchor_frac = round(0.1 + u[, 7L] * 0.8, 4))
}

## Stage 2: power. Figure grid (63 cells, R = 1000), Sobol surface (400
## points, R = 300), and collapse-check cells (see below).
##
## Collapse check (added): the Sobol design as specified does not vary s_ref,
## so power at matched Delta_std / cv across s_ref cannot be computed from
## it. The collapse cells run s_ref in {3e-6, 1.2e-5} at G = 2, n in {3, 5,
## 10}, Delta_std in {0.5, 1}, cv = 1/3, R = 2000; the s_ref = 6e-6 side of
## the comparison is the matching figure-grid cell.
a24_power_grid <- function(R_fig = 1000L, R_surface = 300L, R_collapse = 2000L,
                           npts = 400L) {
    cells <- list()
    for (G in 2:4) for (n in c(2L, 3L, 4L, 5L, 6L, 8L, 10L)) {
        for (d in c(0.5, 1, 1.5)) {
            cells[[length(cells) + 1L]] <- .a24_row("power_fig", "reference",
                "reference", R_fig, n = n, G = G, Delta_std = d)
        }
    }
    pts <- a24_surface_points(npts)
    for (i in seq_len(nrow(pts))) {
        p <- pts[i, ]
        cells[[length(cells) + 1L]] <- .a24_row("power_surface", "sobol_point",
            p$point, R_surface, n = p$n, G = p$G, Delta_std = p$Delta_std,
            cv = p$cv, sigma_atom = p$sigma_atom, L = p$L,
            anchor_frac = p$anchor_frac)
    }
    for (sr in c(3e-6, 1.2e-5)) for (n in c(3L, 5L, 10L)) {
        for (d in c(0.5, 1)) {
            cells[[length(cells) + 1L]] <- .a24_row("power_collapse", "s_ref",
                sr, R_collapse, n = n, G = 2L, Delta_std = d, s_ref = sr)
        }
    }
    .a24_finish(cells)
}

## Stage 3: sensitivities at R = 1000 (reduced from 2000 at the A2-4 scope
## change; MC SE of a Type I rate near 0.05 is 0.0069). The reference cell is G in {2, 3},
## n in {3, 5}, Delta_std in {0, 0.5, 1} (12 cells), run here as well so
## that reference and sensitivity replicates share seeds and pair exactly.
##
## Arms: every arm EXCEPT the slope-only cautionary LMM (`a24_arms_for()`).
## Its claims for the paper (Type I 0.507 at the reference cell, worse at 1 kb
## than 5 kb) were established at A2-3 and Stage 1; its behavior under the
## sensitivities is not a load-bearing claim, and dropping it saves about 18%
## of Stage 3 compute. The arm stays available in the pipeline (`ARM_FUNS`).
##   S0   unbalanced n, G = 2: n = (n_ref, n_treated) in 1:2 {2:4, 3:6, 5:10}
##        and 1:3 {2:6, 3:9}, in both orders (the larger group is the
##        reference group, or the treated group), Delta_std in {0, .5, 1}
##   S1a  AR(1) residuals, phi in {0.3, 0.6, 0.9}
##   S1b  curve floor f in {0.2, 0.4}
##   S2   dropout fraction {0.5%, 2%, 5%} x mean run {1, 5} kb, uniform,
##        all samples
##   S3   residual SD ratio 2 (treated group noisier)
##   S4   slope-CV ratio 2 (treated group more variable)
##   S5   anchor at 0 and at 1 (single arm)
a24_sens_grid <- function(R = 1000L) {
    cells <- list()
    ref <- expand.grid(G = 2:3, n = c(3L, 5L), d = c(0, 0.5, 1))
    add_ref <- function(family, factor, level, ...) {
        for (i in seq_len(nrow(ref))) {
            args <- c(list(family, factor, level, R, n = ref$n[i],
                G = ref$G[i], Delta_std = ref$d[i]), list(...))
            cells[[length(cells) + 1L]] <<- do.call(.a24_row, args)
        }
    }
    add_ref("sens_ref", "reference", "reference")
    ## S0
    designs <- list(c(2, 4), c(3, 6), c(5, 10), c(2, 6), c(3, 9))
    for (dz in designs) for (ord in 1:2) for (d in c(0, 0.5, 1)) {
        nv <- as.integer(if (ord == 1L) dz else rev(dz))
        cells[[length(cells) + 1L]] <- .a24_row("sens_S0", "n_ref_treated",
            paste(nv, collapse = ":"), R, n = nv, G = 2L, Delta_std = d)
    }
    for (phi in c(0.3, 0.6, 0.9)) {
        add_ref("sens_S1a", "phi", phi, sens = list(S1a = list(phi = phi)))
    }
    for (f in c(0.2, 0.4)) {
        add_ref("sens_S1b", "floor", f, sens = list(S1b = list(floor = f)))
    }
    for (fr in c(0.005, 0.02, 0.05)) for (rk in c(1, 5)) {
        add_ref("sens_S2", "dropout_frac_runkb", paste(fr, rk, sep = "_"),
            sens = list(S2 = list(frac = fr, run_kb = rk)))
    }
    add_ref("sens_S3", "sigma_ratio", 2, sens = list(S3 = list(sigma_ratio = 2)))
    add_ref("sens_S4", "cv_ratio", 2, sens = list(S3 = list(cv_ratio = 2)))
    for (a in c(0, 1)) add_ref("sens_S5", "anchor_frac", a, anchor_frac = a)
    .a24_finish(cells)
}

## S3 follow-up (2026-10-24): the Stage 3 S3 cells (residual SD ratio 2) rerun
## at larger sigma_atom, where the within-sample noise term of tau_eff is not
## negligible. 12 S3 cells x sigma_atom in {0.3, 0.5} = 24 cells; everything
## else at reference. No same-sigma baseline cells (scope as specified).
a24_s3rerun_grid <- function(R = 1000L) {
    cells <- list()
    for (sa in c(0.3, 0.5)) for (G in 2:3) for (n in c(3L, 5L)) {
        for (d in c(0, 0.5, 1)) {
            cells[[length(cells) + 1L]] <- .a24_row("sens_S3rerun",
                "sigma_atom", sa, R, n = n, G = G, Delta_std = d,
                sigma_atom = sa, sens = list(S3 = list(sigma_ratio = 2)))
        }
    }
    .a24_finish(cells)
}

## Controlled baseline for the S3 rerun (2026-10-24): the same 24 cells with
## sigma_ratio = 1 (homoscedastic). With no `sens` the scenario_id equals the
## seed_id of the rerun cells, so baseline and rerun datasets share draws.
a24_s3baseline_grid <- function(R = 1000L) {
    cells <- list()
    for (sa in c(0.3, 0.5)) for (G in 2:3) for (n in c(3L, 5L)) {
        for (d in c(0, 0.5, 1)) {
            cells[[length(cells) + 1L]] <- .a24_row("sens_S3baseline",
                "sigma_atom", sa, R, n = n, G = G, Delta_std = d,
                sigma_atom = sa)
        }
    }
    .a24_finish(cells)
}

build_grid <- function(tier) {
    switch(tier,
        pilot = pilot_grid(),
        explore = explore_grid(),
        a23 = a23_grid(),
        a24typeI = a24_typeI_grid(),
        a24power = a24_power_grid(),
        a24sens = a24_sens_grid(),
        a24s3rerun = a24_s3rerun_grid(),
        a24s3baseline = a24_s3baseline_grid(),
        stop("Tier '", tier, "' is not defined.")
    )
}
