# Exploratory run: the one-dimensional centered random-slope structure

Produced by `simulations/scripts/explore_re_centered1d.R`, run at `R = 1000`
over 26 cells on 2026-12-15 (23.4 min, 10 workers). Not part of the
committed Tier 2 study; results are exploratory.

## Question

Under median normalization each sample satisfies `median(log_norm_cov) = 0`,
and because all samples share one bin grid this forces
`b0_i = -b1_i * dtilde + (median residual)` with `dtilde` common across
samples. The per-sample random effects therefore occupy a **one-dimensional**
subspace. The primary model's unstructured 2x2 covariance asks for three
parameters to describe a one-parameter object, which is why `rho` is pinned
near -1 and the fits are so often singular.

Does specifying that subspace directly,
`(0 + distance_centered | sample)` with
`distance_centered = distance_scaled - median(distance_scaled)`,
match the primary test while removing the singular fits?

## Arms

`lmm` (primary), `lmm_diag` (rho = 0), `lmm_slope_only` (the M1 comparator,
random effect pinned at the **anchor**), `lmm_centered1d` (new),
`two_stage_pooled`. All five on identical datasets, same fixed effects,
same distance rescaling, same Kenward-Roger test.

`lmm_slope_only` is **not** the parsimonious model. It constrains the random
effect to the wrong direction in this geometry, and it is catastrophically
anticonservative (Type I 0.42 to 0.69 against a nominal 0.05). The paper
currently defends the unstructured covariance by comparing against it.

## Result

`lmm_centered1d` matches the primary test everywhere tested.

| cell | lmm Type I | centered1d Type I | lmm singular | centered1d singular |
|---|---|---|---|---|
| G2 n2 | 0.042 | 0.043 | 0.53 | 0.02 |
| G3 n2 | 0.047 | 0.048 | 0.31 | 0.00 |
| G2 n3 | 0.047 | 0.047 | 0.21 | 0.00 |
| G3 n3 | 0.055 | 0.055 | 0.09 | 0.00 |
| G2 n5 | 0.049 | 0.049 | 0.03 | 0.00 |
| G3 n5 | 0.044 | 0.043 | 0.01 | 0.00 |

Power is identical at every cell (e.g. G2 n3 effect 1: 0.769 against 0.769;
G2 n5 effect 0.5: 0.563 against 0.563). The two disagree on the
reject / do-not-reject decision in 0.0% to 0.6% of replicates in `null_ref`,
and at most 1.8% in the stress families.

Off-centre anchors behave the same: at arm ratio 1:3, Type I 0.048 against
0.045 and singular 0.14 against 0.00; at 1:9, 0.053 against 0.053 and 0.08
against 0.00.

Under the stress families both remain conservative and track each other
(dropout 0.010 against 0.011; heteroscedastic 0.017 against 0.019), while
singular fits fall from 0.81 to 0.30 and from 0.92 to 0.20. `lmm_diag`
is anticonservative in both (0.072 and 0.162), reproducing the 2026-12-14
D1 result.

## What it does not buy

`tau_recovery.csv` (R = 400): the two structures recover the generating
`tau` identically, to the first decimal of the bias percentage (-9.0%
against -9.0% at G2 n2, -15.2% against -15.3% at G3 n2, and so on). The
downward bias is a small-sample REML property, not a consequence of the
over-specification, so this change does **not** improve
`calc_sample_size()` inputs.

The 1-D model estimates `tau` at exactly zero in 1.8% of replicates at
G = 2, n = 2 and 0.3% at G = 3, n = 2, where the unstructured model never
does. That is the honest "no detectable between-sample slope variation"
case, and `compute_tau_eff()` requires `tau > 0`, so it needs handling.

## Regeneration

    cd simulations
    Rscript scripts/explore_re_centered1d.R 1000 10

Deterministic: seeds derive from scenario id and replicate index, as in the
committed pipeline. `replicates.csv` is not committed (same policy as the
other explore directories); `summary.csv` and `tau_recovery.csv` hold every
number cited above.
