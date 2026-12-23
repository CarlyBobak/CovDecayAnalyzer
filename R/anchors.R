## -------------------------------------------------------------------------
## Verified anchor coordinates for named reference assemblies.
##
## Coordinates are assembly-specific. The same biological feature sits at
## different positions in different HCMV references, and a coordinate
## carried over from the wrong assembly produces a decay analysis that runs
## to completion and reports a p-value. The registry exists so that scripts
## name the assembly rather than typing a number.
##
## Only coordinates confirmed against data in this package's own case study
## belong here. An entry is a claim about a specific assembly, not an
## approximate location of a biological feature.
## -------------------------------------------------------------------------

.ORILYT_ANCHORS <- c(
    TB40E5_JPK_MS_man = 140000
)


#' Verified oriLyt coordinate for a named reference assembly
#'
#' Returns the origin of lytic replication (oriLyt) coordinate for a
#' reference assembly known to this package, for use as the
#' `anchor_position` argument of [fit_decay_slopes()],
#' [test_decay_slopes()] and related functions.
#'
#' @details
#'
#' oriLyt coordinates are properties of an assembly, not of a species.
#' Published HCMV coordinates near 93,000 bp derive from AD169 numbering
#' (GenBank X17403), in which the minimal oriLyt core maps to roughly
#' 92,200 to 93,700 bp. They are **not** correct for `TB40E5_JPK_MS_man`,
#' where oriLyt is at 140,000 bp. Using one assembly's coordinate against
#' another's reference silently measures decay from the wrong place.
#'
#' The registry is deliberately small. It holds only coordinates confirmed
#' against coverage data: in `TB40E5_JPK_MS_man`, ganciclovir-treated
#' wild-type samples show their genome-wide coverage maximum at 135,500 to
#' 142,500 bp, consistent with chain-terminated nascent DNA accumulating at
#' the origin, and show no enrichment at 93,000 bp. If your reference is not
#' listed, determine the coordinate from your own annotation and pass it
#' directly; do not substitute a coordinate from a different assembly.
#'
#' @param reference Character scalar naming a reference assembly, or `NULL`
#'   (the default) to return the whole registry.
#'
#' @return If `reference` is `NULL`, a named numeric vector of all known
#'   oriLyt coordinates in base pairs, names being assembly identifiers.
#'   Otherwise an unnamed numeric scalar: the oriLyt coordinate in base
#'   pairs for that assembly. Errors if the assembly is not in the registry.
#'
#' @seealso [add_distance_from_anchor()], [test_decay_slopes()].
#'
#' @examples
#' ## All known assemblies
#' oriLyt_anchor()
#'
#' ## The coordinate used throughout this package's case study
#' oriLyt_anchor("TB40E5_JPK_MS_man")
#'
#' ## Typical use: name the assembly rather than typing a coordinate
#' fake <- data.frame(
#'     sample = "A1", group = "WT",
#'     bin_mid = c(135000, 140000, 145000),
#'     log_norm_cov = c(-0.1, 0, -0.1)
#' )
#' add_distance_from_anchor(fake, oriLyt_anchor("TB40E5_JPK_MS_man"))
#'
#' @export
oriLyt_anchor <- function(reference = NULL) {
    if (is.null(reference)) return(.ORILYT_ANCHORS)
    if (!is.character(reference) || length(reference) != 1L ||
        is.na(reference)) {
        stop("`reference` must be a single character string, or NULL.")
    }
    if (!reference %in% names(.ORILYT_ANCHORS)) {
        stop(sprintf(paste0(
            "No verified oriLyt coordinate for reference '%s'. ",
            "Known reference(s): %s. Coordinates are assembly-specific: ",
            "determine the value from your own annotation and pass it to ",
            "`anchor_position` directly rather than reusing a coordinate ",
            "from a different assembly."),
            reference, paste(names(.ORILYT_ANCHORS), collapse = ", ")))
    }
    unname(.ORILYT_ANCHORS[[reference]])
}
