## Parametric noncentral-F fit of the Tier 2 Sobol power surface (A2-5).
## Run from simulations/:  Rscript scripts/fit_power_surface.R
## Fits (k, df2_adj) in surface_power() by binomial maximum likelihood
## (the data are n_reject out of 300 datasets; nls would ignore the binomial
## variance), then runs the residual diagnostics.

source("R/surface_fit.R")
source("R/generate.R"); source("R/scenarios.R")
suppressMessages(library(ggplot2))

out <- "results/tier2/power/surface"
d <- load_surface_data(file.path(out, "power-surface-data.csv"))
eps <- 1e-9

nll <- function(par, dat, fit_adj = TRUE) {
    p <- surface_power(dat$Delta_over_tau_eff, dat$n, dat$G,
        k = exp(par[1]), df2_adj = if (fit_adj) par[2] else 0)
    p <- pmin(pmax(p, eps), 1 - eps)
    -sum(dat$n_reject * log(p) + (dat$n_datasets - dat$n_reject) * log(1 - p))
}
fit_k <- function(dat, fit_adj = TRUE) {
    if (fit_adj) {
        o <- optim(c(0, 0), nll, dat = dat, method = "L-BFGS-B",
            lower = c(-3, -5), upper = c(3, 60))
        c(k = exp(o$par[1]), df2_adj = o$par[2], nll = o$value)
    } else {
        o <- optimize(function(lk) nll(lk, dat, FALSE), c(-3, 3))
        c(k = exp(o$minimum), df2_adj = 0, nll = o$objective)
    }
}

## Pooled fits: derivation (k = 1, adj = 0) deviance, k only, k + df2_adj.
pooled_k <- fit_k(d, FALSE); pooled <- fit_k(d, TRUE)
nll_deriv <- nll(c(0, 0), d)
cat("Pooled: derivation nll", round(nll_deriv, 1), "| k only", round(pooled_k[["nll"]], 1),
    "k =", round(pooled_k[["k"]], 3), "| k+adj", round(pooled[["nll"]], 1),
    "k =", round(pooled[["k"]], 3), "adj =", round(pooled[["df2_adj"]], 2), "\n")

## Diagnostics: per-G (k, adj) and per-(G, n) (k only).
perG <- do.call(rbind, lapply(2:4, function(g)
    data.frame(G = g, t(fit_k(d[d$G == g, ], TRUE)))))
perGn <- do.call(rbind, lapply(split(d, list(d$G, d$n)), function(x)
    data.frame(G = x$G[1], n = x$n[1], npts = nrow(x), t(fit_k(x, FALSE)))))
print(perG, digits = 3); print(perGn[order(perGn$G, perGn$n), ], digits = 3, row.names = FALSE)

## Predictions, residuals.
d$pred <- surface_power(d$Delta_over_tau_eff, d$n, d$G, pooled[["k"]], pooled[["df2_adj"]])
d$pred_deriv <- surface_power(d$Delta_over_tau_eff, d$n, d$G)
d$resid <- d$rate - d$pred
d$mc_sd <- sqrt(pmax(d$pred * (1 - d$pred), 1e-6) / d$n_datasets)
d$region <- cut(d$pred, c(-Inf, 0.05, 0.95, Inf), c("pred < 0.05", "0.05-0.95", "pred > 0.95"))
reg <- do.call(rbind, lapply(split(d, d$region), function(x)
    data.frame(region = x$region[1], npts = nrow(x), resid_sd = sd(x$resid),
        resid_rmse = sqrt(mean(x$resid^2)), mean_resid = mean(x$resid),
        mc_sd_expected = sqrt(mean(x$mc_sd^2)))))
print(reg, digits = 3, row.names = FALSE)
cat("RMSE derivation (k=1, adj=0):", round(sqrt(mean((d$rate - d$pred_deriv)^2)), 4),
    "| fitted:", round(sqrt(mean(d$resid^2)), 4), "\n")

## 10-fold CV RMSE of the pooled parametric fit, interior points.
set.seed(20261108); d$fold <- sample(rep(1:10, length.out = nrow(d)))
cvp <- numeric(nrow(d))
for (i in 1:10) {
    f <- fit_k(d[d$fold != i, ], TRUE); te <- d$fold == i
    cvp[te] <- d$rate[te] - surface_power(d$Delta_over_tau_eff[te], d$n[te],
        d$G[te], f[["k"]], f[["df2_adj"]])
}
int <- d$pred > 0.05 & d$pred < 0.95
cat("CV RMSE all:", round(sqrt(mean(cvp^2)), 4), " interior:", round(sqrt(mean(cvp[int]^2)), 4), "\n")

## Residual plots (viridis for continuous colour, Okabe-Ito for G).
oi <- c("#E69F00", "#56B4E9", "#009E73")
vars <- c("Delta_over_tau_eff", "n", "G", SURFACE_NUISANCE, "pred")
d$G_f <- factor(d$G)
pdf("figures/surface-fit-residuals.pdf", width = 10, height = 7)
print(ggplot(d, aes(Delta_over_tau_eff, resid, colour = G_f)) + geom_point(alpha = .8) +
    scale_colour_manual(values = oi, name = "G") + geom_hline(yintercept = 0) +
    scale_x_log10() + labs(title = "Residual vs Delta/tau_eff (log x)", y = "observed - fitted power") + theme_bw())
for (v in setdiff(vars, "Delta_over_tau_eff")) {
    print(ggplot(d, aes(.data[[v]], resid, colour = G_f)) + geom_point(alpha = .8) +
        geom_smooth(aes(group = 1), method = "loess", formula = y ~ x, colour = "black",
            se = FALSE, linewidth = .6) +
        scale_colour_manual(values = oi, name = "G") + geom_hline(yintercept = 0, linetype = 2) +
        labs(title = paste("Residual vs", v), y = "observed - fitted power") + theme_bw())
}
print(ggplot(d, aes(pred, rate, colour = G_f)) + geom_abline() + geom_point(alpha = .8) +
    scale_colour_manual(values = oi, name = "G") +
    labs(title = "Observed vs fitted power", x = "fitted", y = "observed") + theme_bw())
invisible(dev.off())

## Residual association with each nuisance, interior points only.
cat("Spearman(resid, x) on interior points:\n")
print(round(sapply(c("n", "G", SURFACE_NUISANCE, "Delta_over_tau_eff"),
    function(v) cor(d$resid[int], d[[v]][int], method = "spearman")), 3))

## s_ref check on the collapse-check cells (not in the Sobol design).
cc <- read.csv("results/tier2/power/tbl-collapse-tier2.csv")
cc <- cc[cc$arm == "lmm", ]
rows <- do.call(rbind, lapply(seq_len(nrow(cc)), function(i) {
    do.call(rbind, lapply(c("a", "b"), function(s) {
        sr <- cc[[paste0("s_ref_", s)]][i]
        sc <- make_scenario(G = 2L, n = cc$n[i], s_ref = sr, Delta_std = cc$Delta_std[i], cv = cc$cv[i])
        x <- sc$Delta / tau_eff(sc)
        data.frame(pair = i, side = s, n = cc$n[i], s_ref = sr, x = x,
            obs = cc[[paste0("rate_", s)]][i], n_ds = cc[[paste0("n_", s)]][i],
            pred = surface_power(x, cc$n[i], 2, pooled[["k"]], pooled[["df2_adj"]]))
    }))
}))
rows$z <- (rows$obs - rows$pred) / sqrt(pmax(rows$pred * (1 - rows$pred), 1e-4) / rows$n_ds)
cat("s_ref collapse cells: observed vs fitted (|z| > 2 flagged)\n")
print(rows[order(rows$n, rows$x), ], digits = 3, row.names = FALSE)

saveRDS(list(pooled = pooled, pooled_k_only = pooled_k, per_G = perG, per_Gn = perGn,
    regions = reg, data = d), file.path(out, "surface-fit-parametric.rds"))
write.csv(perGn, file.path(out, "surface-fit-per-Gn.csv"), row.names = FALSE)
write.csv(reg, file.path(out, "surface-fit-residual-regions.csv"), row.names = FALSE)
