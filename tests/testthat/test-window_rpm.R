## Window RPM: the arithmetic is checked against hand-computed values on
## flat synthetic coverage, where every quantity has a closed form.

## Scratch directory for generated coverage files, matching the
## tempfile() pattern the other test files use.
.tmpdir <- function() {
    d <- tempfile()
    dir.create(d)
    d
}

## Write a coverage file covering `positions` with per-base depth split
## evenly between the two unique-coverage columns.
.write_cov <- function(positions, depth, dir, name) {
    n <- length(positions)
    depth <- rep_len(depth, n)
    top <- floor(depth / 2)
    dt <- data.frame(
        position = positions,
        unique_top_cov = top,
        unique_bot_cov = depth - top,
        redundant_top_cov = 0L,
        redundant_bot_cov = 0L
    )
    path <- file.path(dir, paste0(name, ".coverage.tab"))
    utils::write.table(dt, path, sep = "\t", row.names = FALSE,
        quote = FALSE)
    path
}

## Two groups of two samples, flat coverage, so RPM is exact.
## Depths differ slightly within each group so the two-sample tests have
## non-zero within-group variance; see the degenerate-input test below for
## the constant case.
.flat_meta <- function(dir, anchor = 1000,
                       depths = c(A1 = 400, A2 = 380, B1 = 100, B2 = 96),
                       library_size = rep(2e6, 4)) {
    nm <- names(depths)
    positions <- seq_len(2 * anchor)
    files <- vapply(seq_along(nm), function(i)
        .write_cov(positions, depths[[i]], dir, nm[i]), character(1))
    data.frame(
        sample = nm,
        group = c("A", "A", "B", "B"),
        library_size = library_size,
        coverage_file = files,
        stringsAsFactors = FALSE
    )
}

.w3 <- list(proximal = c(-150, 150), distal = c(500, 900))


test_that("compute_window_rpm matches hand-computed values", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)
    res <- compute_window_rpm(meta, anchor = 1000, windows = .w3,
        read_length = 150L)

    expect_s3_class(res, "tbl_df")
    expect_equal(nrow(res), 4L * 2L)
    expect_equal(levels(res$window), c("proximal", "distal"))

    a1p <- res[res$sample == "A1" & res$window == "proximal", ]
    ## 850..1150 inclusive is 301 positions at depth 400.
    expect_equal(a1p$n_positions, 301L)
    expect_equal(a1p$window_start, 850)
    expect_equal(a1p$window_end, 1150)
    expect_equal(a1p$mean_cov, 400)
    expect_equal(a1p$approx_reads, 301 * 400 / 150)
    expect_equal(a1p$rpm, (301 * 400 / 150) / (2e6 / 1e6))

    b1d <- res[res$sample == "B1" & res$window == "distal", ]
    ## 1500..1900 inclusive is 401 positions at depth 100.
    expect_equal(b1d$n_positions, 401L)
    expect_equal(b1d$approx_reads, 401 * 100 / 150)
    expect_equal(b1d$rpm, (401 * 100 / 150) / 2)
})


test_that("rpm scales inversely with library size", {
    dir <- .tmpdir()
    base <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    dir2 <- .tmpdir()
    doubled <- compute_window_rpm(
        .flat_meta(dir2, library_size = rep(4e6, 4)),
        anchor = 1000, windows = .w3)

    expect_equal(doubled$rpm, base$rpm / 2)
    ## The depth columns are untouched by the denominator.
    expect_equal(doubled$approx_reads, base$approx_reads)
})


test_that("read_length divides the base sum", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)
    r150 <- compute_window_rpm(meta, anchor = 1000, windows = .w3,
        read_length = 150L)
    r75 <- compute_window_rpm(meta, anchor = 1000, windows = .w3,
        read_length = 75L)
    expect_equal(r75$rpm, r150$rpm * 2)
})


test_that("a reference name resolves through oriLyt_anchor", {
    dir <- .tmpdir()
    anchor <- oriLyt_anchor("TB40E5_JPK_MS_man")
    positions <- seq(anchor - 50, anchor + 50)
    meta <- data.frame(
        sample = c("s1", "s2"),
        group = c("A", "B"),
        library_size = c(1e6, 1e6),
        coverage_file = c(
            .write_cov(positions, 300, dir, "s1"),
            .write_cov(positions, 100, dir, "s2")
        ),
        stringsAsFactors = FALSE
    )
    w <- list(core = c(-10, 10))
    by_name <- compute_window_rpm(meta, anchor = "TB40E5_JPK_MS_man",
        windows = w)
    by_number <- compute_window_rpm(meta, anchor = 140000, windows = w)

    expect_equal(by_name$rpm, by_number$rpm)
    expect_equal(by_name$window_start, rep(anchor - 10, 2))
    expect_equal(attr(by_name, "anchor"), 140000)
    expect_error(compute_window_rpm(meta, anchor = "Merlin", windows = w),
        "No verified oriLyt coordinate")
})


test_that("compute_window_rpm validates its inputs", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)

    expect_error(compute_window_rpm(meta[, c("sample", "group")],
        anchor = 1000), "missing required column")
    expect_error(
        compute_window_rpm(meta, anchor = 1000,
            library_size_col = "host_reads"),
        "host_reads")
    expect_error(compute_window_rpm(rbind(meta, meta), anchor = 1000),
        "duplicated")
    expect_error(compute_window_rpm(meta, anchor = -5), "positive number")
    expect_error(compute_window_rpm(meta, anchor = 1000, read_length = 0),
        "positive number")
    expect_error(
        compute_window_rpm(meta, anchor = 1000, windows = list(c(1, 2))),
        "unique, non-empty names")
    expect_error(
        compute_window_rpm(meta, anchor = 1000,
            windows = list(bad = c(100, 10))),
        "start >= end")
    expect_error(
        compute_window_rpm(meta, anchor = 1000, windows = list(bad = 1)),
        "length 2")

    expect_error(
        compute_window_rpm(transform(meta, library_size = "x"),
            anchor = 1000),
        "must be numeric")
})


test_that("a window running off the reference warns", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)
    expect_warning(
        compute_window_rpm(meta, anchor = 1000,
            windows = list(over = c(900, 1500))),
        "extend past the positions present")
})


test_that("test_window_rpm takes explicit contrasts", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)

    named <- test_window_rpm(rpm, contrasts = list(c("A", "B")))
    expect_equal(nrow(named), 2L)
    expect_equal(as.character(named$window), c("proximal", "distal"))
    expect_true(all(named$method == "Welch t"))

    as_df <- test_window_rpm(rpm,
        contrasts = data.frame(group1 = "A", group2 = "B"))
    expect_equal(named$p_value, as_df$p_value)

    ## NULL means every pairwise comparison, which here is the same one.
    expect_equal(nrow(test_window_rpm(rpm, contrasts = NULL)), 2L)

    ## A contrast list shared across a study may name absent groups.
    expect_message(
        kept <- test_window_rpm(rpm,
            contrasts = list(c("A", "B"), c("A", "Z"))),
        "Dropped 1 contrast")
    expect_equal(nrow(kept), 2L)
    expect_equal(unique(kept$group2), "B")
    expect_error(
        suppressMessages(test_window_rpm(rpm, contrasts = list(c("Y", "Z")))),
        "No contrast names groups present")
    expect_error(test_window_rpm(rpm, contrasts = list(c("A", "A"))),
        "compares a group with itself")
    expect_error(test_window_rpm(rpm, contrasts = list("A")), "length 2")
})


test_that("p_adjust_by chooses the correction family", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)

    joint <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        p_adjust_by = "all")
    per_window <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        p_adjust_by = "window")

    ## One contrast per window: correcting within a window changes nothing.
    expect_equal(per_window$p_adjusted, per_window$p_value)
    ## Correcting across both windows does.
    expect_true(all(joint$p_adjusted >= joint$p_value))
    expect_false(isTRUE(all.equal(joint$p_adjusted, per_window$p_adjusted)))
})


test_that("the wilcoxon option is honoured", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    w <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        test = "wilcox")
    expect_true(all(w$method == "Wilcoxon rank sum"))
})


test_that("constant input gives NA rather than an error", {
    dir <- .tmpdir()
    ## Both groups internally constant: t.test() refuses this input.
    meta <- .flat_meta(dir, depths = c(A1 = 400, A2 = 400,
        B1 = 100, B2 = 100))
    rpm <- compute_window_rpm(meta, anchor = 1000, windows = .w3)
    expect_warning(
        res <- test_window_rpm(rpm, contrasts = list(c("A", "B"))),
        "could not be computed")
    expect_true(all(is.na(res$p_value)))
    expect_equal(nrow(res), 2L)
    ## The plot still builds, with the brackets labelled NA.
    expect_warning(p <- plot_window_rpm(rpm, contrasts = list(c("A", "B"))),
        "could not be computed")
    expect_s3_class(p, "ggplot")
})


test_that("a group with one usable sample gives NA with a warning", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)
    meta$group <- c("A", "A", "B", "C")
    rpm <- compute_window_rpm(meta, anchor = 1000, windows = .w3)
    expect_warning(
        res <- test_window_rpm(rpm, contrasts = list(c("A", "B"))),
        "Fewer than two usable samples")
    expect_true(all(is.na(res$p_value)))
})


test_that("plot_window_rpm runs end to end and carries its table", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)

    p <- plot_window_rpm(rpm, contrasts = list(c("A", "B")))
    expect_s3_class(p, "ggplot")
    expect_equal(nrow(attr(p, "contrasts")), 2L)
    expect_silent(invisible(ggplot2::ggplot_build(p)))

    bare <- plot_window_rpm(rpm, test = "none")
    expect_null(attr(bare, "contrasts"))
    expect_s3_class(bare, "ggplot")

    no_points <- plot_window_rpm(rpm, contrasts = list(c("A", "B")),
        show_points = FALSE)
    expect_s3_class(no_points, "ggplot")

    expect_error(plot_window_rpm(rpm, group_col = "nope"),
        "missing required column")
    expect_error(plot_window_rpm(rpm, show_points = NA), "TRUE or FALSE")
})


test_that("labels rename groups and set x-axis order", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    lab <- c(B = "Treated", A = "Untreated")

    res <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        labels = lab)
    ## Contrasts are named in key space and come back in display space.
    expect_equal(res$group1, rep("Untreated", 2L))
    expect_equal(res$group2, rep("Treated", 2L))

    p <- plot_window_rpm(rpm, contrasts = list(c("A", "B")), labels = lab)
    built <- ggplot2::ggplot_build(p)
    ## Order follows the labels vector, not the alphabetical group order.
    expect_equal(levels(built$plot$data$.group), c("Treated", "Untreated"))
})


test_that("labels leave the numbers alone", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    plain <- test_window_rpm(rpm, contrasts = list(c("A", "B")))
    labelled <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        labels = c(A = "Untreated", B = "Treated"))
    expect_equal(plain$p_value, labelled$p_value)
    expect_equal(plain$difference, labelled$difference)
})


test_that("contrasts may be given in display space too", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    lab <- c(A = "Untreated", B = "Treated")
    by_key <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        labels = lab)
    by_label <- test_window_rpm(rpm,
        contrasts = list(c("Untreated", "Treated")), labels = lab)
    expect_equal(by_key$p_value, by_label$p_value)

    as_df <- test_window_rpm(rpm,
        contrasts = data.frame(group1 = "A", group2 = "B"), labels = lab)
    expect_equal(by_key$group1, as_df$group1)
})


test_that("a labels vector may cover absent conditions", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    ## One vector shared across a study names conditions this run lacks.
    lab <- c(A = "Untreated", B = "Treated", C = "Mock", D = "Mutant")
    res <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        labels = lab)
    expect_equal(res$group1, rep("Untreated", 2L))
    expect_s3_class(plot_window_rpm(rpm, labels = lab), "ggplot")
})


test_that("partly-labelled groups keep their own values", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)
    meta$group <- c("A", "A", "B", "B")
    rpm <- compute_window_rpm(meta, anchor = 1000, windows = .w3)
    p <- plot_window_rpm(rpm, labels = c(B = "Treated"), test = "none")
    ## The named group leads; the unnamed one passes through after it.
    expect_equal(levels(ggplot2::ggplot_build(p)$plot$data$.group),
        c("Treated", "A"))
})


test_that("labels are validated", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    expect_error(test_window_rpm(rpm, labels = c("Untreated", "Treated")),
        "non-empty name")
    expect_error(test_window_rpm(rpm, labels = c(A = "X", B = "X")),
        "duplicated label")
    expect_error(test_window_rpm(rpm, labels = c(A = NA_character_)),
        "non-empty label")
    expect_error(test_window_rpm(rpm, labels = list(A = "X")),
        "named character vector")
})


test_that("no labels leaves group values unchanged", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    res <- test_window_rpm(rpm, contrasts = list(c("A", "B")))
    expect_equal(res$group1, rep("A", 2L))
    p <- plot_window_rpm(rpm, test = "none")
    expect_equal(levels(ggplot2::ggplot_build(p)$plot$data$.group),
        c("A", "B"))
})


test_that("a missing library size gives NA rpm, not a failed run", {
    dir <- .tmpdir()
    meta <- .flat_meta(dir)
    meta$library_size[2] <- NA_real_
    meta$library_size[3] <- 0

    expect_warning(res <- compute_window_rpm(meta, anchor = 1000,
        windows = .w3), "missing or non-positive")
    ## Only the affected samples lose rpm; depth is untouched.
    expect_true(all(is.na(res$rpm[res$sample %in% c("A2", "B1")])))
    expect_true(all(is.finite(res$rpm[res$sample %in% c("A1", "B2")])))
    expect_true(all(is.finite(res$mean_cov)))
    expect_true(all(is.finite(res$approx_reads)))
})


test_that("value chooses the column compared and drawn", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)

    ## mean_cov is the default, and is not the rpm column.
    default <- test_window_rpm(rpm, contrasts = list(c("A", "B")))
    by_cov <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        value = "mean_cov")
    by_rpm <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        value = "rpm")
    expect_equal(default$difference, by_cov$difference)
    expect_true(all(default$value == "mean_cov"))
    expect_true(all(by_rpm$value == "rpm"))
    expect_false(isTRUE(all.equal(by_cov$difference, by_rpm$difference)))

    ## mean_cov divides the base sum by the window width, rpm divides it
    ## by read_length times the library size in millions, so the ratio is
    ## (150 * 2) / n_positions and differs between windows of unlike width.
    n_pos <- vapply(as.character(by_cov$window), function(w)
        unique(rpm$n_positions[as.character(rpm$window) == w]), numeric(1))
    expect_equal(by_cov$difference / by_rpm$difference,
        unname(150 * 2 / n_pos))

    p_cov <- plot_window_rpm(rpm, contrasts = list(c("A", "B")))
    p_rpm <- plot_window_rpm(rpm, contrasts = list(c("A", "B")),
        value = "rpm")
    expect_equal(ggplot2::ggplot_build(p_cov)$plot$labels$y,
        "Mean coverage in window")
    expect_equal(ggplot2::ggplot_build(p_rpm)$plot$labels$y,
        "Reads per million")
})


test_that("the default correction family is per window", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    default <- test_window_rpm(rpm, contrasts = list(c("A", "B")))
    per_window <- test_window_rpm(rpm, contrasts = list(c("A", "B")),
        p_adjust_by = "window")
    expect_equal(default$p_adjusted, per_window$p_adjusted)
    ## One contrast per window, so the default leaves p-values untouched.
    expect_equal(default$p_adjusted, default$p_value)
})


test_that("facet_scales is settable and defaults to free_y", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    expect_false(ggplot2::ggplot_build(
        plot_window_rpm(rpm, test = "none"))$layout$facet_params$free$y ==
        FALSE)
    expect_false(ggplot2::ggplot_build(
        plot_window_rpm(rpm, test = "none",
            facet_scales = "fixed"))$layout$facet_params$free$y)
})


test_that("the default fill is one grey, and a palette maps it", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)

    mono <- plot_window_rpm(rpm, test = "none")
    ## No fill aesthetic mapped, and no discrete fill scale added.
    expect_false("fill" %in% names(mono$layers[[1]]$mapping))
    expect_false("fill" %in% names(mono$mapping))
    expect_false(any(vapply(mono$scales$scales,
        function(s) "fill" %in% s$aesthetics, logical(1))))
    expect_equal(mono$layers[[1]]$aes_params$fill, "grey80")

    coloured <- plot_window_rpm(rpm, test = "none", palette = "okabe_ito")
    expect_true("fill" %in% names(coloured$mapping))
    expect_true(any(vapply(coloured$scales$scales,
        function(s) "fill" %in% s$aesthetics, logical(1))))
    expect_null(coloured$layers[[1]]$aes_params$fill)
})


test_that("palette is validated", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    expect_error(plot_window_rpm(rpm, test = "none", palette = 1),
        "palette")
    expect_error(plot_window_rpm(rpm, test = "none",
        palette = c("okabe_ito", "Set2")), "palette")
})


test_that("by_window returns one titled plot per window", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    panels <- plot_window_rpm(rpm, contrasts = list(c("A", "B")),
        by_window = TRUE)

    expect_type(panels, "list")
    expect_equal(names(panels), levels(rpm$window))
    expect_true(all(vapply(panels, ggplot2::is_ggplot, logical(1))))

    for (w in names(panels)) {
        q <- panels[[w]]
        ## No facet left, and the window name has moved into the title.
        expect_equal(q$labels$title, w)
        ## Each panel holds only its own window's rows, in the plot data
        ## and in every layer that carried data of its own. A layer's data
        ## is a reference object shared between plots unless each plot is
        ## built separately, so the emptiness check is the point here: the
        ## sharing bug drains these frames rather than mislabelling them.
        expect_equal(unique(as.character(q$data$window)), w)
        for (L in q$layers) {
            d <- L$data
            if (is.data.frame(d) && "window" %in% names(d)) {
                expect_gt(nrow(d), 0L)
                expect_equal(unique(as.character(d$window)), w)
            }
        }
        ## The brackets, their labels and the headroom all survive.
        geoms <- vapply(q$layers, function(L) class(L$geom)[1], character(1))
        expect_true(all(c("GeomSegment", "GeomText", "GeomBlank") %in% geoms))
        ## The attached table is this window's contrast rows.
        ctab <- attr(q, "contrasts")
        expect_equal(nrow(ctab), 1L)
        expect_equal(as.character(ctab$window), w)
        expect_silent(invisible(ggplot2::ggplot_build(q)))
    }

    ## The faceted plot is unchanged, and carries every window's rows.
    faceted <- plot_window_rpm(rpm, contrasts = list(c("A", "B")))
    expect_true(ggplot2::is_ggplot(faceted))
    expect_equal(nrow(attr(faceted, "contrasts")), length(panels))
})


test_that("by_window is validated", {
    dir <- .tmpdir()
    rpm <- compute_window_rpm(.flat_meta(dir), anchor = 1000,
        windows = .w3)
    expect_error(plot_window_rpm(rpm, test = "none", by_window = "yes"),
        "by_window")
})
