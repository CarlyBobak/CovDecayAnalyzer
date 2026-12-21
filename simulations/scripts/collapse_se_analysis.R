## Collapse check at the 12 collapse cells plus their reference-s_ref partners
## (methods-restructure session, M10). Run from simulations/:
##   Rscript scripts/collapse_se_analysis.R
## Cells: primary model (arm "lmm"), G = 2, n {3,5,10}, Delta_std {0.5, 1},
## s_ref {3e-6, 6e-6, 1.2e-5}; rates from tbl-collapse-tier2.csv.
## For each cell: Delta/tau_eff from the generator geometry, surface-predicted
## power at that value, residual (measured - predicted) and z = residual / SE
## with SE = sqrt(p_hat (1 - p_hat) / R). For each pair of s_ref levels at the
## same (n, Delta_std): the observed paired difference minus the difference
## the surface predicts at each cell's own Delta/tau_eff, with the SE of the
## difference of two independent binomial proportions.
source("R/setup.R"); load_sim()
suppressMessages(pkgload::load_all("..", quiet = TRUE))
tb <- read.csv("results/tier2/power/tbl-collapse-tier2.csv")
tb <- tb[tb$arm == "lmm", ]
cells <- unique(rbind(
    data.frame(n = tb$n, Delta_std = tb$Delta_std, s_ref = tb$s_ref_a, rate = tb$rate_a, R = tb$n_a),
    data.frame(n = tb$n, Delta_std = tb$Delta_std, s_ref = tb$s_ref_b, rate = tb$rate_b, R = tb$n_b)))
cells$x <- vapply(seq_len(nrow(cells)), function(i) {
    sc <- make_scenario(G = 2L, n = cells$n[i], Delta_std = cells$Delta_std[i], s_ref = cells$s_ref[i])
    sc$Delta / tau_eff(sc)
}, numeric(1))
cells$pred <- CovDecayAnalyzer:::.surface_power(cells$x, cells$n, 2, 0.05)
cells$resid <- cells$rate - cells$pred
cells$se <- sqrt(pmax(cells$rate * (1 - cells$rate), 0.25 / cells$R) / cells$R)
cells$z <- cells$resid / cells$se
cells <- cells[order(cells$n, cells$Delta_std, cells$s_ref), ]
write.csv(cells, "results/tier2/power/tbl-collapse-se-cells.csv", row.names = FALSE)
pr <- do.call(rbind, lapply(split(cells, list(cells$n, cells$Delta_std)), function(g) {
    p <- combn(nrow(g), 2)
    do.call(rbind, lapply(seq_len(ncol(p)), function(j) {
        a <- g[p[1, j], ]; b <- g[p[2, j], ]
        d <- b$rate - a$rate; ed <- b$pred - a$pred
        se <- sqrt(a$se^2 + b$se^2)
        data.frame(n = a$n, Delta_std = a$Delta_std, s_ref_a = a$s_ref, s_ref_b = b$s_ref,
            x_a = a$x, x_b = b$x, obs_diff = d, surface_diff = ed, se_diff = se,
            z_obs_minus_surface = (d - ed) / se)
    }))
}))
write.csv(pr, "results/tier2/power/tbl-collapse-se-pairs.csv", row.names = FALSE)
cat("cells:", nrow(cells), " |z|>2:", sum(abs(cells$z) > 2), " max|z|:", round(max(abs(cells$z)), 2),
    " RMS z:", round(sqrt(mean(cells$z^2)), 2), "\n")
cat("pairs:", nrow(pr), " |z|>2:", sum(abs(pr$z_obs_minus_surface) > 2), " max|z|:",
    round(max(abs(pr$z_obs_minus_surface)), 2), " RMS z:", round(sqrt(mean(pr$z_obs_minus_surface^2)), 2), "\n")
print(round(cells[, c("n", "Delta_std", "s_ref", "x", "rate", "pred", "z")], 3))
