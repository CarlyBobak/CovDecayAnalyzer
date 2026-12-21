## Collapse diagnostic for the Tier 2 Sobol power surface (A2-5).
## Run from simulations/:  Rscript scripts/surface_collapse_diagnostic.R
##
## Gate for the parametric fit: does power depend on (n, G, Delta/tau_eff)
## alone, or does any nuisance parameter need its own curve?

source("R/surface_fit.R")
suppressMessages({library(ggplot2); library(mgcv)})

d <- load_surface_data("results/tier2/power/surface/power-surface-data.csv")
d$z <- sqrt(d$ncp_shape)   # sqrt(n (G-1)/G) * Delta/tau_eff
d$n_band <- cut(d$n, c(1, 4, 8, 12), labels = c("n 2-4", "n 5-8", "n 9-12"))
d$G_lab <- paste0("G = ", d$G)

lab <- c(cv = "slope CV (cv)", sigma_atom = "atom noise (sigma_atom)",
    L = "genome length (L)", anchor_frac = "anchor fraction")

## Plot 1 pages: power vs Delta/tau_eff, faceted by G x n band, one page
## per nuisance parameter. Plot 2 pages: power vs the noncentrality-scaled
## effect z, pooled over (n, G).
pages <- list()
for (v in SURFACE_NUISANCE) {
    pages[[length(pages) + 1L]] <- ggplot(d,
        aes(Delta_over_tau_eff, rate, colour = .data[[v]])) +
        geom_point(size = 1.4, alpha = 0.85) +
        facet_grid(G_lab ~ n_band) +
        scale_colour_viridis_c(name = lab[[v]]) +
        labs(x = "Delta / tau_eff", y = "measured power (300 datasets)",
            title = paste("Power vs Delta/tau_eff, coloured by", lab[[v]])) +
        theme_bw(base_size = 10)
}
for (v in SURFACE_NUISANCE) {
    pages[[length(pages) + 1L]] <- ggplot(d, aes(z, rate, colour = .data[[v]])) +
        geom_point(size = 1.4, alpha = 0.85) +
        scale_colour_viridis_c(name = lab[[v]]) +
        labs(x = "sqrt(n (G-1)/G) * Delta / tau_eff",
            y = "measured power (300 datasets)",
            title = paste("Pooled collapse variable, coloured by", lab[[v]])) +
        theme_bw(base_size = 10)
}
dir.create("figures", showWarnings = FALSE)
pdf("figures/collapse-diagnostic.pdf", width = 9, height = 6.5)
for (p in pages) print(p)
invisible(dev.off())

## Quantitative gate (PLAN.md 4.2): 10-fold CV RMSE of a binomial GAM in
## (z, n, G) alone vs the same plus one nuisance smooth at a time.
set.seed(20261108)
d$fold <- sample(rep(1:10, length.out = nrow(d)))
d$succ <- d$n_reject; d$fail <- d$n_datasets - d$n_reject
cv_rmse <- function(extra) {
    f <- paste("cbind(succ, fail) ~ s(z, k = 8) + s(n, k = 5) + G",
        if (length(extra)) paste("+", paste0("s(", extra, ", k = 4)", collapse = " + ")))
    err <- unlist(lapply(1:10, function(i) {
        m <- gam(as.formula(f), family = binomial, data = d[d$fold != i, ])
        te <- d[d$fold == i, ]
        pr <- predict(m, te, type = "response")
        (pr - te$rate)
    }))
    c(rmse = sqrt(mean(err^2)))
}
interior <- d$rate > 0.05 & d$rate < 0.95
res <- data.frame(model = c("base (z, n, G)", paste("+", SURFACE_NUISANCE),
    "+ all four"), stringsAsFactors = FALSE)
res$cv_rmse <- c(cv_rmse(character()),
    vapply(SURFACE_NUISANCE, cv_rmse, numeric(1)), cv_rmse(SURFACE_NUISANCE))
## Monte Carlo floor: binomial SD at 300 datasets, averaged over points.
mc <- sqrt(mean(d$rate * (1 - d$rate) / d$n_datasets))
cat(sprintf("Monte Carlo SD floor (all points): %.4f; interior points: %.4f\n",
    mc, sqrt(mean((d$rate * (1 - d$rate) / d$n_datasets)[interior]))))
print(res, digits = 4)
utils::write.csv(res, "results/tier2/power/surface/collapse-cv-rmse.csv",
    row.names = FALSE)
