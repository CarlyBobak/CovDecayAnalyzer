## Build the package-internal power surface (R/sysdata.rda) from the Tier 2
## parametric fit (A2-5). Run from the repository root:
##   Rscript simulations/scripts/build_fitted_surface.R
## `fit_power_surface.R` must have been run first.

fit <- readRDS("simulations/results/tier2/power/surface/surface-fit-parametric.rds")
d <- fit$data

fitted_surface <- list(
    k = unname(fit$pooled[["k"]]),
    df2_adj = unname(fit$pooled[["df2_adj"]]),
    alpha_fit = 0.05,
    n_points = nrow(d),
    n_datasets = unique(d$n_datasets),
    rmse = sqrt(mean(d$resid^2)),
    support = list(
        min_bins = 40L,
        bias_short = mean(d$resid[d$pred > 0.05 & d$pred < 0.95 & d$L < 2e5]),
        sd_short = sd(d$resid[d$pred > 0.05 & d$pred < 0.95 & d$L < 2e5])
    ),
    domain = list(n = range(d$n), G = range(d$G),
        Delta_over_tau_eff = range(d$Delta_over_tau_eff))
)
str(fitted_surface)
usethis::use_data(fitted_surface, internal = TRUE, overwrite = TRUE)
