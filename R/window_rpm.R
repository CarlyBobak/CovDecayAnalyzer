## =========================================================================
## Per-sample viral reads per million in fixed windows around the anchor.
##
## The slope analysis in this package asks how fast coverage falls away
## from the anchor. It does not separate a change in height at the anchor
## from a change in height in the tail: a sample with more origin activity
## and a sample with longer nascent strands can produce the same slope.
## Comparing per-sample read depth in a narrow window at the anchor against
## depth in distal windows separates the two.
##
## These functions are descriptive. They summarize depth and annotate
## group comparisons; they are not a second inferential method, and the
## calibration work in the paper does not cover them. For a test of whether
## decay differs between groups, use test_decay_slopes().
## =========================================================================


## Default windows, as multiples of the anchor position: a narrow window at
## the anchor and two distal windows on either side. Distal windows sit far
## enough out that nascent-strand length separates them from the anchor,
## and are wide enough that the read-length conversion below is stable.
.WINDOW_RPM_DEFAULTS <- list(
    proximal    = c(-1500, 1500),
    distal_down = c(45000, 50000),
    distal_up   = c(-50000, -45000)
)


## Read one coverage file and return position plus the summed depth over
## `coverage_columns`. Parallels read_coverage_tab(), but the summed
## columns are caller-chosen rather than fixed.
#' @importFrom data.table fread
#' @noRd
.read_window_coverage <- function(path, coverage_columns) {
    if (!is.character(path) || length(path) != 1L || is.na(path)) {
        stop("`coverage_file` must be a single non-NA character string.")
    }
    if (!file.exists(path)) {
        stop(sprintf("Coverage file not found: %s", path))
    }
    dt <- data.table::fread(path)
    needed <- c("position", coverage_columns)
    missing_cols <- setdiff(needed, names(dt))
    if (length(missing_cols) > 0L) {
        stop(sprintf(
            "Coverage file %s is missing required column(s): %s",
            path, paste(missing_cols, collapse = ", ")
        ))
    }
    depth <- rowSums(as.matrix(dt[, coverage_columns, with = FALSE]))
    data.table::data.table(position = dt$position, depth = depth)
}


## Validate a window list and return it with names in a stable order.
#' @noRd
.validate_windows <- function(windows, anchor) {
    if (!is.list(windows) || length(windows) == 0L) {
        stop("`windows` must be a non-empty list, or NULL for the defaults.")
    }
    nms <- names(windows)
    if (is.null(nms) || any(!nzchar(nms)) || anyDuplicated(nms) > 0L) {
        stop("`windows` must have unique, non-empty names.")
    }
    for (nm in nms) {
        w <- windows[[nm]]
        if (!is.numeric(w) || length(w) != 2L || any(!is.finite(w))) {
            stop(sprintf(
                "Window '%s' must be a numeric vector of length 2, c(start, end).",
                nm))
        }
        if (w[1] >= w[2]) {
            stop(sprintf("Window '%s' has start >= end (%g, %g).",
                nm, w[1], w[2]))
        }
    }
    windows
}


#' Per-sample reads per million in windows around the anchor
#'
#' Computes approximate per-sample read depth, expressed as reads per
#' million library reads, in each of several windows defined relative to an
#' anchor position. A narrow window at the anchor and wider windows further
#' away separate a change in height at the anchor from a change in height
#' in the tail, which a decay slope on its own cannot do.
#'
#' @details
#'
#' This is a descriptive summary, not a test. It reports depth; it makes no
#' claim about whether a difference between groups is larger than sampling
#' variation. [test_decay_slopes()] remains the inferential procedure, and
#' it is the one the paper's simulations characterize.
#'
#' **The read-count approximation.** Per-base coverage is summed across the
#' window and divided by `read_length` to approximate the number of reads
#' that fell in it. The approximation is exact when every read lies wholly
#' inside the window and all reads are the same length. Reads straddling a
#' boundary are counted fractionally, so a window of width `w` carries an
#' edge error of order `read_length / w`: under one percent for the default
#' 5 kb distal windows at a 150 bp read length, and about ten percent for
#' the default 3 kb proximal window. The error is a property of the window
#' geometry rather than of the sample, so it is common to every group and
#' cancels in a between-group comparison. It does not cancel in a
#' comparison between windows of different widths, so read absolute RPM
#' values across windows with that in mind.
#'
#' **The denominator.** `library_size_col` names the column holding the
#' read count each sample is normalized against. The package divides by
#' whatever number you supply and does not count reads itself. In a
#' dual-genome experiment, where viral and host reads come from one
#' library, host reads are the usual choice: the viral fraction varies by
#' orders of magnitude between samples, so normalizing to total reads would
#' put the quantity being measured into the denominator. Host reads instead
#' express the result as viral depth per unit of cellular material. In a
#' single-genome experiment, total mapped reads are the natural choice.
#' Either way the column is yours to compute; the units of the result are
#' the units of that column.
#'
#' @param sample_metadata A data.frame or tibble with one row per sample.
#'   Must contain `sample`, `coverage_file`, and the column named by
#'   `library_size_col`. Any other columns are carried through to the
#'   result, which is how `group` reaches [plot_window_rpm()].
#' @param anchor Either a numeric anchor position in base pairs, or a
#'   character scalar naming a reference assembly in the registry, which is
#'   resolved with [oriLyt_anchor()].
#' @param windows A named list of `c(start, end)` pairs **relative to the
#'   anchor**, in base pairs, where negative values lie before the anchor.
#'   `NULL` (the default) uses a 3 kb proximal window and two 5 kb distal
#'   windows at 45 to 50 kb on either side. The defaults assume a reference
#'   long enough to contain them; on a shorter reference, supply your own.
#' @param read_length Positive number. Nominal read length in base pairs,
#'   used for the coverage-to-reads conversion described above.
#' @param coverage_columns Character vector of columns in each coverage
#'   file to sum. Defaults to the four breseq depth columns.
#' @param library_size_col Character scalar naming the column of
#'   `sample_metadata` holding each sample's library size. See Details.
#'
#' @return A tibble with one row per sample and window, carrying every
#'   column of `sample_metadata` plus:
#'   \describe{
#'     \item{`window`}{factor, levels in the order given in `windows`.}
#'     \item{`window_start`, `window_end`}{absolute window bounds in bp.}
#'     \item{`n_positions`}{positions of the window present in the file.}
#'     \item{`mean_cov`}{mean per-base depth over those positions.}
#'     \item{`approx_reads`}{summed depth divided by `read_length`.}
#'     \item{`rpm`}{`approx_reads` per million library reads.}
#'   }
#'   The name of the library size column is recorded in
#'   `attr(result, "library_size_col")`.
#'
#' @seealso [plot_window_rpm()] to plot the result,
#'   [test_window_rpm()] for the group comparisons on their own,
#'   [test_decay_slopes()] for the inferential decay test.
#'
#' @examples
#' ## The shipped example genome is 2000 bp with the anchor at 1000, so
#' ## the default windows do not fit. Scale them to the reference.
#' meta <- data.frame(
#'     sample = c("A1", "A2", "B1", "B2"),
#'     group = c("WT-GCV", "WT-GCV", "WT+GCV", "WT+GCV"),
#'     library_size = c(2.0e6, 2.2e6, 1.9e6, 2.1e6),
#'     coverage_file = system.file(
#'         "extdata", c("A1", "A2", "B1", "B2"),
#'         "08_mutation_identification", "Exported.coverage.tab",
#'         package = "CovDecayAnalyzer"
#'     ),
#'     stringsAsFactors = FALSE
#' )
#' rpm <- compute_window_rpm(
#'     meta,
#'     anchor = 1000,
#'     windows = list(
#'         proximal    = c(-150, 150),
#'         distal_down = c(500, 900),
#'         distal_up   = c(-900, -500)
#'     ),
#'     read_length = 150L
#' )
#' head(rpm)
#'
#' @importFrom data.table rbindlist data.table
#' @importFrom tibble as_tibble
#' @export
compute_window_rpm <- function(sample_metadata,
                               anchor,
                               windows = NULL,
                               read_length = 150L,
                               coverage_columns = c(
                                   "unique_top_cov", "unique_bot_cov",
                                   "redundant_top_cov", "redundant_bot_cov"
                               ),
                               library_size_col = "library_size") {
    if (!is.data.frame(sample_metadata)) {
        stop("`sample_metadata` must be a data.frame or tibble.")
    }
    if (!is.character(library_size_col) || length(library_size_col) != 1L) {
        stop("`library_size_col` must be a single character string.")
    }
    required <- c("sample", "coverage_file", library_size_col)
    missing_meta <- setdiff(required, names(sample_metadata))
    if (length(missing_meta) > 0L) {
        stop(sprintf(
            "`sample_metadata` is missing required column(s): %s. ",
            paste(missing_meta, collapse = ", ")),
            sprintf(paste0(
                "`%s` holds the read count each sample is normalized ",
                "against; in a dual-genome experiment that is usually the ",
                "host read count."), library_size_col))
    }
    if (anyDuplicated(sample_metadata$sample) > 0L) {
        stop("`sample_metadata$sample` contains duplicated values.")
    }
    if (!is.character(coverage_columns) || length(coverage_columns) == 0L) {
        stop("`coverage_columns` must be a non-empty character vector.")
    }
    if (!is.numeric(read_length) || length(read_length) != 1L ||
        !is.finite(read_length) || read_length <= 0) {
        stop("`read_length` must be a single positive number.")
    }

    if (is.character(anchor)) {
        anchor <- oriLyt_anchor(anchor)
    }
    if (!is.numeric(anchor) || length(anchor) != 1L || !is.finite(anchor) ||
        anchor <= 0) {
        stop(paste0("`anchor` must be a single positive number, or a ",
            "reference name known to `oriLyt_anchor()`."))
    }

    lib <- sample_metadata[[library_size_col]]
    if (!is.numeric(lib)) {
        stop(sprintf("`%s` must be numeric.", library_size_col))
    }
    ## A sample whose library size is missing or non-positive gets an NA
    ## rpm rather than taking the run down. On a batch job that is one
    ## blank bar instead of no output; mean_cov is unaffected.
    lib_bad <- !is.finite(lib) | lib <= 0
    if (any(lib_bad)) {
        warning(sprintf(paste0(
            "`%s` is missing or non-positive for %d sample(s), whose `rpm` ",
            "is NA: %s. `mean_cov` and `approx_reads` are unaffected."),
            library_size_col, sum(lib_bad),
            paste(sample_metadata$sample[lib_bad], collapse = ", ")),
            call. = FALSE)
    }

    if (is.null(windows)) windows <- .WINDOW_RPM_DEFAULTS
    windows <- .validate_windows(windows, anchor)
    win_names <- names(windows)

    per_sample <- vector("list", nrow(sample_metadata))
    short <- character(0)
    for (i in seq_len(nrow(sample_metadata))) {
        cov <- .read_window_coverage(
            sample_metadata$coverage_file[[i]], coverage_columns)
        rows <- vector("list", length(win_names))
        for (k in seq_along(win_names)) {
            w <- windows[[win_names[k]]]
            start <- anchor + w[1]
            end <- anchor + w[2]
            sel <- cov$position >= start & cov$position <= end
            n_pos <- sum(sel)
            expected <- floor(end) - ceiling(start) + 1L
            if (n_pos < expected) {
                short <- c(short, win_names[k])
            }
            base_sum <- if (n_pos > 0L) sum(cov$depth[sel]) else NA_real_
            approx_reads <- base_sum / read_length
            rows[[k]] <- data.table::data.table(
                window       = win_names[k],
                window_start = start,
                window_end   = end,
                n_positions  = n_pos,
                mean_cov     = if (n_pos > 0L) base_sum / n_pos else NA_real_,
                approx_reads = approx_reads,
                rpm          = if (lib_bad[[i]]) NA_real_ else
                    approx_reads / (lib[[i]] / 1e6)
            )
        }
        meta_row <- sample_metadata[i, , drop = FALSE]
        rownames(meta_row) <- NULL
        per_sample[[i]] <- cbind(
            meta_row[rep(1L, length(win_names)), , drop = FALSE],
            data.table::rbindlist(rows)
        )
    }

    if (length(short) > 0L) {
        warning(sprintf(paste0(
            "Window(s) %s extend past the positions present in at least one ",
            "coverage file. `mean_cov` is averaged over the positions that ",
            "are present, and `rpm` is summed over them, so both understate ",
            "a window that runs off the end of the reference."),
            paste(unique(short), collapse = ", ")), call. = FALSE)
    }

    out <- do.call(rbind, per_sample)
    rownames(out) <- NULL
    out$window <- factor(out$window, levels = win_names)
    out <- tibble::as_tibble(out)
    attr(out, "library_size_col") <- library_size_col
    attr(out, "anchor") <- anchor
    out
}


## Map contrast group names through `labels`. A name that is already a
## display label is left alone, so a caller may use either space.
#' @noRd
.relabel_contrasts <- function(contrasts, labels) {
    if (is.null(contrasts) || is.null(labels)) return(contrasts)
    if (is.data.frame(contrasts)) {
        if (all(c("group1", "group2") %in% names(contrasts))) {
            contrasts$group1 <- .relabel(contrasts$group1, labels)
            contrasts$group2 <- .relabel(contrasts$group2, labels)
        }
        return(contrasts)
    }
    if (is.list(contrasts)) {
        return(lapply(contrasts, function(x)
            if (is.character(x)) .relabel(x, labels) else x))
    }
    contrasts
}


## Expand `contrasts` into a two-column character matrix of group pairs,
## validating every name against the levels actually present.
#' @importFrom utils combn
#' @noRd
.resolve_contrasts <- function(contrasts, levels_present) {
    if (is.null(contrasts)) {
        if (length(levels_present) < 2L) {
            stop("At least two groups are needed to form a contrast.")
        }
        cmb <- combn(levels_present, 2L)
        return(cbind(group1 = cmb[1, ], group2 = cmb[2, ]))
    }
    if (is.data.frame(contrasts)) {
        if (!all(c("group1", "group2") %in% names(contrasts))) {
            stop(paste0("A `contrasts` data.frame must have columns ",
                "`group1` and `group2`."))
        }
        mat <- cbind(group1 = as.character(contrasts$group1),
                     group2 = as.character(contrasts$group2))
    } else if (is.list(contrasts)) {
        bad <- !vapply(contrasts, function(x)
            is.character(x) && length(x) == 2L, logical(1))
        if (any(bad)) {
            stop(paste0("Each element of `contrasts` must be a character ",
                "vector of length 2, c(group1, group2)."))
        }
        mat <- do.call(rbind, contrasts)
        colnames(mat) <- c("group1", "group2")
    } else {
        stop(paste0("`contrasts` must be NULL, a list of length-2 character ",
            "vectors, or a data.frame with `group1` and `group2`."))
    }
    if (nrow(mat) == 0L) stop("`contrasts` is empty.")
    if (any(mat[, 1] == mat[, 2])) {
        stop("A contrast compares a group with itself.")
    }
    ## A contrast list shared across a study names groups this run may not
    ## have. Drop those and say so, rather than refusing the whole call.
    keep <- mat[, 1] %in% levels_present & mat[, 2] %in% levels_present
    if (any(!keep)) {
        message(sprintf(
            "Dropped %d contrast(s) naming group(s) absent from the data: %s.",
            sum(!keep),
            paste(unique(setdiff(as.vector(mat[!keep, , drop = FALSE]),
                levels_present)), collapse = ", ")))
    }
    mat <- mat[keep, , drop = FALSE]
    if (nrow(mat) == 0L) {
        stop(sprintf(paste0(
            "No contrast names groups present in the data. Groups present: ",
            "%s."), paste(levels_present, collapse = ", ")))
    }
    mat
}


## -------------------------------------------------------------------------
## Display labels.
##
## A pipeline names its conditions with keys that are convenient to type
## and wrong to print. `labels` maps key to display label. It is applied to
## the group column and to the contrasts together, so a caller names
## contrasts in the same space its data is in and the plot comes out in
## display space.
## -------------------------------------------------------------------------

## Validate a labels vector. NULL passes through.
#' @noRd
.validate_labels <- function(labels) {
    if (is.null(labels)) return(NULL)
    if (!is.character(labels) || length(labels) == 0L) {
        stop(paste0("`labels` must be a named character vector mapping ",
            "condition keys to display labels, or NULL."))
    }
    nms <- names(labels)
    if (is.null(nms) || any(is.na(nms)) || any(!nzchar(nms))) {
        stop("`labels` must have a non-empty name for every element.")
    }
    if (anyDuplicated(nms) > 0L) {
        stop(sprintf("`labels` has duplicated name(s): %s.",
            paste(unique(nms[duplicated(nms)]), collapse = ", ")))
    }
    if (any(is.na(labels)) || any(!nzchar(labels))) {
        stop("`labels` must have a non-empty label for every element.")
    }
    if (anyDuplicated(labels) > 0L) {
        ## Two keys sharing a display label would silently merge groups.
        stop(sprintf("`labels` has duplicated label(s): %s.",
            paste(unique(labels[duplicated(labels)]), collapse = ", ")))
    }
    labels
}


## Map values through `labels`, leaving anything unlisted untouched. A
## labels vector covering conditions absent from this dataset is normal:
## one vector is usually shared across a study's analyses.
#' @noRd
.relabel <- function(x, labels) {
    if (is.null(labels)) return(as.character(x))
    x <- as.character(x)
    hit <- match(x, names(labels))
    ifelse(is.na(hit), x, unname(labels)[hit])
}


## Group levels in display order: labelled groups in the order given in
## `labels`, then anything unlabelled in the order it already had.
#' @noRd
.label_levels <- function(values_raw, labels, fallback_order) {
    if (is.null(labels)) return(fallback_order)
    labelled <- unname(labels)[names(labels) %in% unique(values_raw)]
    present <- .relabel(fallback_order, labels)
    c(labelled, setdiff(present, labelled))
}


#' Group comparisons of window RPM
#'
#' Compares per-sample RPM between groups within each window, for the
#' contrasts you specify. Returns the comparison table that
#' [plot_window_rpm()] annotates.
#'
#' @details
#'
#' These are two-sample comparisons on per-sample summaries, the design the
#' paper's simulations show to be the weaker of the available options at
#' small replicate counts. Treat the result as a description of the depth
#' differences rather than as the study's inference, and keep
#' [test_decay_slopes()] as the test of record.
#'
#' Supplying `contrasts` is preferred to taking every pairwise comparison.
#' A study usually has a few comparisons that were planned in advance, and
#' naming them keeps the multiplicity correction proportional to the
#' question rather than to the number of groups that happen to be present.
#'
#' @param rpm_table Output of [compute_window_rpm()], carrying a group
#'   column.
#' @param group_col Character scalar naming the group column.
#' @param contrasts `NULL` for all pairwise comparisons, a list of
#'   `c("group1", "group2")` character pairs, or a data.frame with columns
#'   `group1` and `group2`.
#' @param labels Named character vector mapping condition keys to display
#'   labels, or `NULL` to leave group values untouched. Names are the values
#'   in the group column; elements are what gets printed. The mapping is
#'   applied to the group column and to `contrasts` together, so contrasts
#'   are named with the same keys the data uses. Group order follows the
#'   order of `labels`; any group it does not name keeps its own value and
#'   sorts after the ones it does. Entries naming conditions absent from
#'   this dataset are ignored, so one vector can be shared across a study.
#' @param value Which column to compare and draw: `"mean_cov"` (the
#'   default), the mean per-base depth in the window, or `"rpm"`, that depth
#'   converted to reads per million library reads. Use `"rpm"` only when the
#'   library size was counted on the same reads that produced the coverage.
#'   If anything between the two equalized depth, downsampling most often,
#'   the denominator carries variation the numerator no longer has and
#'   `"rpm"` adds noise without adding meaning. `"mean_cov"` is the quantity
#'   the slope analysis works on.
#' @param test `"t"` for a Welch two-sample t test, or `"wilcox"` for a
#'   Wilcoxon rank sum test.
#' @param p_adjust Multiplicity correction passed to [stats::p.adjust()].
#' @param p_adjust_by `"window"` (the default) corrects within each window.
#'   `"all"` corrects across every contrast in every window jointly, which
#'   is the more conservative family and worth considering when the windows
#'   are panels of one figure rather than separate questions. Changing it
#'   changes which comparisons clear a threshold.
#'
#' A comparison that cannot be computed, because a group has fewer than
#' two usable values or because a two-sample test refuses the input, gets
#' an `NA` p-value and a warning naming it. The remaining comparisons are
#' returned as usual.
#'
#' @return A tibble with one row per contrast per window: `window`,
#'   `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`, `difference`,
#'   `statistic`, `p_value`, `p_adjusted`, `value`, `method`. `value`
#'   records which column was compared.
#'
#' @seealso [compute_window_rpm()], [plot_window_rpm()].
#'
#' @examples
#' meta <- data.frame(
#'     sample = c("A1", "A2", "B1", "B2"),
#'     group = c("WT-GCV", "WT-GCV", "WT+GCV", "WT+GCV"),
#'     library_size = c(2.0e6, 2.2e6, 1.9e6, 2.1e6),
#'     coverage_file = system.file(
#'         "extdata", c("A1", "A2", "B1", "B2"),
#'         "08_mutation_identification", "Exported.coverage.tab",
#'         package = "CovDecayAnalyzer"
#'     ),
#'     stringsAsFactors = FALSE
#' )
#' rpm <- compute_window_rpm(meta, anchor = 1000, windows = list(
#'     proximal = c(-150, 150), distal_down = c(500, 900)))
#' test_window_rpm(rpm, contrasts = list(c("WT-GCV", "WT+GCV")))
#'
#' @importFrom stats t.test wilcox.test p.adjust
#' @importFrom tibble as_tibble
#' @export
test_window_rpm <- function(rpm_table,
                            group_col = "group",
                            contrasts = NULL,
                            labels = NULL,
                            value = c("mean_cov", "rpm"),
                            test = c("t", "wilcox"),
                            p_adjust = "holm",
                            p_adjust_by = c("window", "all")) {
    test <- match.arg(test)
    value <- match.arg(value)
    labels <- .validate_labels(labels)
    p_adjust_by <- match.arg(p_adjust_by)
    if (!is.data.frame(rpm_table)) {
        stop("`rpm_table` must be a data.frame or tibble.")
    }
    needed <- c("window", value, group_col)
    missing_cols <- setdiff(needed, names(rpm_table))
    if (length(missing_cols) > 0L) {
        stop(sprintf(
            "`rpm_table` is missing required column(s): %s.",
            paste(missing_cols, collapse = ", ")))
    }
    measure <- rpm_table[[value]]
    grp_raw <- as.character(rpm_table[[group_col]])
    raw_order <- if (is.factor(rpm_table[[group_col]])) {
        intersect(levels(rpm_table[[group_col]]), unique(grp_raw))
    } else {
        sort(unique(grp_raw))
    }
    ## Groups and contrasts move into display space together, so a caller
    ## names contrasts by the keys its data uses.
    grp <- .relabel(grp_raw, labels)
    levels_present <- .label_levels(grp_raw, labels, raw_order)
    contrasts <- .relabel_contrasts(contrasts, labels)
    pairs <- .resolve_contrasts(contrasts, levels_present)

    win_levels <- if (is.factor(rpm_table$window)) {
        levels(droplevels(rpm_table$window))
    } else {
        unique(as.character(rpm_table$window))
    }

    rows <- list()
    thin <- character(0)
    degenerate <- character(0)
    for (w in win_levels) {
        in_w <- as.character(rpm_table$window) == w
        for (r in seq_len(nrow(pairs))) {
            g1 <- pairs[r, 1]; g2 <- pairs[r, 2]
            x <- measure[in_w & grp == g1]
            y <- measure[in_w & grp == g2]
            x <- x[is.finite(x)]; y <- y[is.finite(y)]
            if (length(x) < 2L || length(y) < 2L) {
                thin <- c(thin, sprintf("%s in %s",
                    paste(g1, g2, sep = " vs "), w))
                stat <- NA_real_; pval <- NA_real_
            } else {
                ## A two-sample test can fail on input that is otherwise
                ## valid: t.test() stops when both groups are constant,
                ## which n = 2 makes reachable. Report NA rather than
                ## taking the caller's plot down with it.
                fit <- tryCatch({
                    if (test == "t") {
                        stats::t.test(x, y)
                    } else {
                        suppressWarnings(
                            stats::wilcox.test(x, y, exact = FALSE))
                    }
                }, error = function(e) e)
                if (inherits(fit, "error")) {
                    degenerate <- c(degenerate, sprintf("%s in %s (%s)",
                        paste(g1, g2, sep = " vs "), w,
                        conditionMessage(fit)))
                    stat <- NA_real_; pval <- NA_real_
                } else {
                    stat <- unname(fit$statistic); pval <- fit$p.value
                }
            }
            rows[[length(rows) + 1L]] <- data.frame(
                window     = w,
                group1     = g1,
                group2     = g2,
                n1         = length(x),
                n2         = length(y),
                mean1      = if (length(x)) mean(x) else NA_real_,
                mean2      = if (length(y)) mean(y) else NA_real_,
                difference = if (length(x) && length(y)) mean(x) - mean(y) else NA_real_,
                statistic  = stat,
                p_value    = pval,
                value      = value,
                method     = if (test == "t") "Welch t" else "Wilcoxon rank sum",
                stringsAsFactors = FALSE
            )
        }
    }
    out <- do.call(rbind, rows)

    if (length(thin) > 0L) {
        warning(sprintf(paste0(
            "Fewer than two usable samples per group for %d comparison(s); ",
            "p-values are NA. First: %s."),
            length(thin), thin[1]), call. = FALSE)
    }
    if (length(degenerate) > 0L) {
        warning(sprintf(paste0(
            "%d comparison(s) could not be computed and have NA p-values. ",
            "First: %s."),
            length(degenerate), degenerate[1]), call. = FALSE)
    }

    out$p_adjusted <- if (p_adjust_by == "all") {
        stats::p.adjust(out$p_value, method = p_adjust)
    } else {
        unsplit(lapply(split(out$p_value, out$window),
                       stats::p.adjust, method = p_adjust),
                out$window)
    }
    out$window <- factor(out$window, levels = win_levels)
    out <- out[, c("window", "group1", "group2", "n1", "n2", "mean1",
                   "mean2", "difference", "statistic", "p_value",
                   "p_adjusted", "value", "method")]
    rownames(out) <- NULL
    tibble::as_tibble(out)
}


## Axis label for each measure the plot can draw.
.VALUE_LABELS <- c(
    mean_cov = "Mean coverage in window",
    rpm = "Reads per million"
)


## "p = 0.013", or "p < 0.001" below the printable floor.
#' @noRd
.format_p <- function(p) {
    vapply(p, function(x) {
        if (!is.finite(x)) return("p = NA")
        if (x < 0.001) return("p < 0.001")
        sprintf("p = %.3f", x)
    }, character(1))
}


#' Plot window RPM by group, with group comparisons annotated
#'
#' Faceted bar plot of mean RPM per group in each window, with standard
#' error bars, optional per-sample points, and a bracket over each
#' contrast carrying its adjusted p-value. Panels share one y axis,
#' because the comparison the plot exists to make is between windows.
#'
#' @details
#'
#' The comparisons are computed by [test_window_rpm()]; see there for what
#' they do and do not establish. The full comparison table is attached to
#' the returned plot as `attr(p, "contrasts")`, so a caller does not have
#' to recompute it to report the numbers.
#'
#' Brackets are drawn with `geom_segment()` and `geom_text()` rather than
#' through an annotation package, which keeps the plot a plain ggplot
#' object with no dependency beyond ggplot2.
#'
#' @param rpm_table Output of [compute_window_rpm()], carrying a group
#'   column.
#' @param group_col Character scalar naming the group column.
#' @param contrasts `NULL` for all pairwise comparisons, or the planned
#'   contrasts as a list of `c("group1", "group2")` pairs or a data.frame
#'   with `group1` and `group2`. Passed to [test_window_rpm()].
#' @param labels Named character vector mapping condition keys to display
#'   labels, or `NULL` to leave group values untouched. Names are the values
#'   in the group column; elements are what gets printed. The mapping is
#'   applied to the group column and to `contrasts` together, so contrasts
#'   are named with the same keys the data uses. Group order follows the
#'   order of `labels`; any group it does not name keeps its own value and
#'   sorts after the ones it does. Entries naming conditions absent from
#'   this dataset are ignored, so one vector can be shared across a study.
#' @param value Which column to compare and draw: `"mean_cov"` (the
#'   default), the mean per-base depth in the window, or `"rpm"`, that depth
#'   converted to reads per million library reads. Use `"rpm"` only when the
#'   library size was counted on the same reads that produced the coverage.
#'   If anything between the two equalized depth, downsampling most often,
#'   the denominator carries variation the numerator no longer has and
#'   `"rpm"` adds noise without adding meaning. `"mean_cov"` is the quantity
#'   the slope analysis works on.
#' @param test `"t"`, `"wilcox"`, or `"none"` to draw no brackets.
#' @param p_adjust Multiplicity correction passed to [stats::p.adjust()].
#' @param p_adjust_by `"window"` (the default) corrects within each window.
#'   `"all"` corrects across every contrast in every window jointly, which
#'   is the more conservative family and worth considering when the windows
#'   are panels of one figure rather than separate questions. Changing it
#'   changes which comparisons clear a threshold.
#' @param facet_scales `"free_y"` (the default) gives each window its own
#'   y scale. `"fixed"` puts every window on one scale, which makes the
#'   difference between windows legible at the cost of within-window
#'   detail.
#' @param show_points Logical. Overlay per-sample points.
#' @param palette Character scalar or `NULL`. `NULL`, the default, fills
#'   every bar the same grey. The groups are already named on the x axis,
#'   and a colour key here would not line up with the decay plots, where
#'   `labels` can put the same group at a different palette position. Name
#'   `"okabe_ito"` for the package's colorblind-safe palette, or a Brewer
#'   palette for that scale. The fill repeats the x axis labels, so no
#'   legend is drawn; add one with `+ theme(legend.position = "right")`.
#' @param by_window Logical. `FALSE`, the default, returns one faceted
#'   plot. `TRUE` returns a named list of one plot per window, each
#'   titled with the window name and carrying only that window's
#'   comparison rows, for figures whose panels are assembled separately.
#'
#' @return A ggplot object, with the comparison table attached as
#'   `attr(p, "contrasts")`. With `by_window = TRUE`, a named list of such
#'   objects, one per window, in window order.
#'
#' @seealso [compute_window_rpm()], [test_window_rpm()].
#'
#' @examples
#' meta <- data.frame(
#'     sample = c("A1", "A2", "B1", "B2"),
#'     group = c("WT-GCV", "WT-GCV", "WT+GCV", "WT+GCV"),
#'     library_size = c(2.0e6, 2.2e6, 1.9e6, 2.1e6),
#'     coverage_file = system.file(
#'         "extdata", c("A1", "A2", "B1", "B2"),
#'         "08_mutation_identification", "Exported.coverage.tab",
#'         package = "CovDecayAnalyzer"
#'     ),
#'     stringsAsFactors = FALSE
#' )
#' rpm <- compute_window_rpm(meta, anchor = 1000, windows = list(
#'     proximal = c(-150, 150), distal_down = c(500, 900)))
#' plot_window_rpm(rpm, contrasts = list(c("WT-GCV", "WT+GCV")))
#'
#' ## Display labels: contrasts stay in the data's own key space.
#' plot_window_rpm(
#'     rpm,
#'     contrasts = list(c("WT-GCV", "WT+GCV")),
#'     labels = c("WT-GCV" = "Untreated", "WT+GCV" = "Ganciclovir")
#' )
#'
#' ## One plot per window, to save or arrange separately.
#' panels <- plot_window_rpm(rpm, contrasts = list(c("WT-GCV", "WT+GCV")),
#'                           by_window = TRUE)
#' names(panels)
#'
#' @importFrom ggplot2 ggplot aes geom_col geom_errorbar geom_jitter
#'   geom_segment geom_text facet_wrap labs theme_minimal theme
#'   element_text ggtitle geom_blank
#' @importFrom stats sd
#' @export
plot_window_rpm <- function(rpm_table,
                            group_col = "group",
                            contrasts = NULL,
                            labels = NULL,
                            value = c("mean_cov", "rpm"),
                            test = c("t", "wilcox", "none"),
                            p_adjust = "holm",
                            p_adjust_by = c("window", "all"),
                            facet_scales = c("free_y", "fixed"),
                            show_points = TRUE,
                            palette = NULL,
                            by_window = FALSE) {
    test <- match.arg(test)
    value <- match.arg(value)
    facet_scales <- match.arg(facet_scales)
    labels <- .validate_labels(labels)
    p_adjust_by <- match.arg(p_adjust_by)
    if (!is.data.frame(rpm_table)) {
        stop("`rpm_table` must be a data.frame or tibble.")
    }
    needed <- c("window", value, group_col)
    missing_cols <- setdiff(needed, names(rpm_table))
    if (length(missing_cols) > 0L) {
        stop(sprintf(
            "`rpm_table` is missing required column(s): %s.",
            paste(missing_cols, collapse = ", ")))
    }
    if (!is.logical(show_points) || length(show_points) != 1L ||
        is.na(show_points)) {
        stop("`show_points` must be TRUE or FALSE.")
    }
    if (!is.logical(by_window) || length(by_window) != 1L ||
        is.na(by_window)) {
        stop("`by_window` must be TRUE or FALSE.")
    }
    if (!is.null(palette) &&
        (!is.character(palette) || length(palette) != 1L)) {
        stop(paste0("`palette` must be a single character string, or NULL ",
            "for the monochrome default."))
    }

    dat <- as.data.frame(rpm_table)
    raw_order <- if (is.factor(dat[[group_col]])) {
        intersect(levels(dat[[group_col]]),
            unique(as.character(dat[[group_col]])))
    } else {
        sort(unique(as.character(dat[[group_col]])))
    }
    dat$.group <- factor(
        .relabel(dat[[group_col]], labels),
        levels = .label_levels(as.character(dat[[group_col]]), labels,
            raw_order))
    if (!is.factor(dat$window)) dat$window <- factor(dat$window)
    dat$.value <- dat[[value]]
    dat <- dat[is.finite(dat$.value), , drop = FALSE]
    if (nrow(dat) == 0L) {
        stop(sprintf("`rpm_table` has no finite `%s` values.", value))
    }

    ## Per-group summary: mean and standard error within each window.
    key <- interaction(dat$window, dat$.group, drop = TRUE)
    summ <- do.call(rbind, lapply(split(dat, key), function(d) {
        n <- nrow(d)
        data.frame(
            window = d$window[1],
            .group = d$.group[1],
            mean_rpm = mean(d$.value),
            sem = if (n > 1L) stats::sd(d$.value) / sqrt(n) else NA_real_,
            stringsAsFactors = FALSE
        )
    }))
    summ$window <- factor(as.character(summ$window), levels = levels(dat$window))
    summ$.group <- factor(as.character(summ$.group), levels = levels(dat$.group))
    rownames(summ) <- NULL

    ctab <- NULL
    if (test != "none") {
        ctab <- test_window_rpm(rpm_table, group_col = group_col,
            contrasts = contrasts, labels = labels, value = value,
            test = test, p_adjust = p_adjust, p_adjust_by = p_adjust_by)
    }

    mono <- is.null(palette)

    ## Bracket geometry is computed once, over every window, so that the
    ## per-window plots annotate exactly what the faceted one does.
    br <- NULL
    headroom <- NULL
    if (!is.null(ctab) && nrow(ctab) > 0L) {
        br <- .bracket_positions(dat, summ, ctab, levels(dat$.group))
        if (nrow(br) == 0L) {
            br <- NULL
        } else {
            ## Headroom per panel, so a free y scale still clears the
            ## topmost bracket label in each one.
            headroom <- do.call(rbind, lapply(split(br, br$window),
                function(d) data.frame(window = d$window[1],
                    y = max(d$y) * 1.06)))
            headroom$window <- factor(as.character(headroom$window),
                levels = levels(dat$window))
        }
    }

    ## Each plot is assembled from scratch. A ggplot's layers are reference
    ## objects, so building one plot and editing copies of it would have
    ## every copy share, and overwrite, one set of layer data.
    assemble <- function(summ_i, dat_i, br_i, head_i, title) {
        ## Monochrome unless a palette is named. Groups are already
        ## labelled on the x axis, and a colour key here would not line up
        ## with the decay plots, where the same group can sit at a
        ## different palette position.
        q <- if (mono) {
            ggplot2::ggplot(summ_i,
                ggplot2::aes(x = .data$.group, y = .data$mean_rpm)) +
            ggplot2::geom_col(width = 0.7, fill = "grey80",
                colour = "black", linewidth = 0.3)
        } else {
            ggplot2::ggplot(summ_i,
                ggplot2::aes(x = .data$.group, y = .data$mean_rpm,
                    fill = .data$.group)) +
            ggplot2::geom_col(width = 0.7, colour = "black",
                linewidth = 0.3)
        }
        q <- q +
            ggplot2::geom_errorbar(
                ggplot2::aes(ymin = pmax(0, .data$mean_rpm - .data$sem),
                    ymax = .data$mean_rpm + .data$sem),
                width = 0.2, na.rm = TRUE)
        if (show_points) {
            q <- q + ggplot2::geom_jitter(
                data = dat_i,
                ggplot2::aes(x = .data$.group, y = .data$.value),
                inherit.aes = FALSE, width = 0.12, height = 0,
                size = 1.6, alpha = 0.8)
        }
        if (is.null(title)) {
            q <- q + ggplot2::facet_wrap(~window, scales = facet_scales)
        } else {
            q <- q + ggplot2::ggtitle(title)
        }
        if (!mono) {
            q <- q + .palette_scale(palette, nlevels(dat$.group),
                aesthetic = "fill")
        }
        q <- q +
            ggplot2::labs(x = NULL, y = .VALUE_LABELS[[value]],
                fill = NULL) +
            ggplot2::theme_minimal(base_size = 14) +
            ggplot2::theme(
                axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                ## The x axis already names every group, so a fill legend
                ## would repeat it.
                legend.position = "none"
            )
        if (!is.null(br_i) && nrow(br_i) > 0L) {
            q <- q +
                ggplot2::geom_segment(
                    data = br_i, inherit.aes = FALSE,
                    ggplot2::aes(x = .data$x1, xend = .data$x2,
                        y = .data$y, yend = .data$y),
                    linewidth = 0.3) +
                ggplot2::geom_text(
                    data = br_i, inherit.aes = FALSE,
                    ggplot2::aes(x = (.data$x1 + .data$x2) / 2,
                        y = .data$y, label = .data$label),
                    vjust = -0.4, size = 3)
        }
        if (!is.null(head_i) && nrow(head_i) > 0L) {
            q <- q + ggplot2::geom_blank(
                data = head_i, inherit.aes = FALSE,
                ggplot2::aes(x = 1, y = .data$y))
        }
        q
    }

    if (!by_window) {
        p <- assemble(summ, dat, br, headroom, title = NULL)
        attr(p, "contrasts") <- ctab
        return(p)
    }

    ## One plot per window, each titled with the window name since the
    ## facet strip is gone, and carrying that window's comparison rows.
    wins <- levels(dat$window)
    keep <- function(d, w) {
        if (is.null(d)) return(NULL)
        d[as.character(d$window) == w, , drop = FALSE]
    }
    out <- lapply(wins, function(w) {
        q <- assemble(keep(summ, w), keep(dat, w), keep(br, w),
            keep(headroom, w), title = w)
        if (!is.null(ctab)) attr(q, "contrasts") <- keep(ctab, w)
        q
    })
    names(out) <- wins
    out
}


## Stack one bracket per contrast above the tallest mark in its facet.
#' @noRd
.bracket_positions <- function(dat, summ, ctab, group_levels) {
    rows <- list()
    for (w in levels(dat$window)) {
        sub <- ctab[as.character(ctab$window) == w, , drop = FALSE]
        if (nrow(sub) == 0L) next
        in_w <- as.character(dat$window) == w
        sw <- summ[as.character(summ$window) == w, , drop = FALSE]
        top <- max(c(dat$.value[in_w],
                     sw$mean_rpm + ifelse(is.na(sw$sem), 0, sw$sem)),
                   na.rm = TRUE)
        step <- if (is.finite(top) && top > 0) top * 0.12 else 1
        for (r in seq_len(nrow(sub))) {
            rows[[length(rows) + 1L]] <- data.frame(
                window = w,
                x1 = match(sub$group1[r], group_levels),
                x2 = match(sub$group2[r], group_levels),
                y = top + step * r,
                label = .format_p(sub$p_adjusted[r]),
                stringsAsFactors = FALSE
            )
        }
    }
    if (length(rows) == 0L) {
        return(data.frame(window = character(0), x1 = numeric(0),
            x2 = numeric(0), y = numeric(0), label = character(0)))
    }
    out <- do.call(rbind, rows)
    out$window <- factor(out$window, levels = levels(dat$window))
    out
}
