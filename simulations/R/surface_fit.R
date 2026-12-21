## =========================================================================
## Power surface: data preparation and the noncentral-F form (A2-5).
##
## The collapse variable is `Delta / tau_eff`, with `tau_eff` as the
## generator defines it (scenarios.R): the per-sample slope SD,
## sqrt(tau^2 + sigma_bin^2 / Sxx), no factor of n. The sampling variance of
## the group contrast enters through the noncentrality parameter instead.
##
## The primary model is log_cov ~ distance * group +
## (0 + distance_centered | sample), so the group-by-distance F test sits at
## the sample level. (Before 2026-12-15 the random part was the unstructured
## (1 + distance | sample); the derivation below is unchanged, since it uses
## only the per-sample slope SD, but the fitted constants predate the
## respecification and need refitting. See NOTES.md.) With n samples
## in each of G groups and one group shifted by Delta,
##   ncp = k * n * (G - 1) / G * (Delta / tau_eff)^2,
##   df1 = G - 1,  df2 = G * (n - 1) + df2_adj,
## where k = 1 and df2_adj = 0 under the derivation. The fit estimates both.
## =========================================================================

SURFACE_NUISANCE <- c("cv", "sigma_atom", "L", "anchor_frac")

#' Read the Tier 2 Sobol power surface and attach the collapse variables.
#'
#' `Delta_over_tau_eff` is recomputed from the generative inputs
#' (`s_ref * Delta_std / tau_eff`) and checked against the `delta_std` column
#' the generator recorded.
#' @return Data frame, one row per Sobol point, with `s_ref`, `Delta`,
#'   `Delta_over_tau_eff`, `ncp_shape` (= `n (G - 1) / G * (Delta/tau_eff)^2`)
#'   and `n_total` added.
load_surface_data <- function(path, s_ref = 6e-6, tol = 1e-8) {
    d <- utils::read.csv(path, stringsAsFactors = FALSE)
    d$s_ref <- s_ref
    d$Delta <- d$s_ref * d$Delta_std
    d$Delta_over_tau_eff <- d$Delta / d$tau_eff
    if (max(abs(d$Delta_over_tau_eff / d$delta_std - 1)) > tol) {
        stop("Recomputed Delta / tau_eff disagrees with the recorded `delta_std`.")
    }
    d$ncp_shape <- d$n * (d$G - 1) / d$G * d$Delta_over_tau_eff^2
    d$n_total <- d$n * d$G
    d
}

#' Power of the Kenward-Roger F test under the noncentral-F form.
#' @param x Standardized effect `Delta / tau_eff`.
#' @param k Scale on the noncentrality parameter (1 under the derivation).
#' @param df2_adj Additive adjustment to `G * (n - 1)`.
surface_power <- function(x, n, G, k = 1, df2_adj = 0, alpha = 0.05) {
    df1 <- G - 1
    df2 <- pmax(G * (n - 1) + df2_adj, 1)
    ncp <- k * n * (G - 1) / G * x^2
    stats::pf(stats::qf(1 - alpha, df1, df2), df1, df2, ncp = ncp,
        lower.tail = FALSE)
}
