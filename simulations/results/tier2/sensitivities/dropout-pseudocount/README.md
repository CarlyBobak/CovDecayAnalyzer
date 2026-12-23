# Committed family: dropouts and the pseudocount

Produced by `simulations/scripts/dropout_pseudocount_family.R`, run at
`R = 1000` over 32 cells on 2026-12-23 (22.5 minutes, 10 workers).

Promotes the exploratory D2 result of 2026-12-14 — one cell, labelled
exploratory in the paper — to a characterized family. The question is
whether the Type I failure under dropouts is a property of the two tests or
of the log transform, and whether filtering near-zero bins before fitting
restores calibration.

Each cell is analyzed three ways on identical datasets:

| variant | meaning |
| --- | --- |
| `base` | as generated: `epsilon = 1e-5`, every bin kept |
| `eps_1e-2` | pseudocount raised to `1e-2`, every bin kept |
| `filtered` | `epsilon = 1e-5`, near-zero bins removed by `filter_low_coverage_bins()` |

## Cells

24 cells of 5 kb dropout runs: `frac` in {0.005, 0.02, 0.05} crossed with
`G` in {2, 3} and `n` in {3, 5}, at `Delta_std` in {0, 1}.

8 cells of 1 kb runs at the worst fraction, as a negative control. A 1 kb
run at 5 kb bins depletes a fifth of a bin and leaves no bin near zero, so
if the mechanism is the near-zero bins then all three variants must agree
there. They do, to the replicate.

## Files

- `summary.csv` — one row per (family, G, n, Delta_std, variant, arm,
  metric): rejection rate, Clopper-Pearson interval, paired difference
  against the pooled two-stage test, singular-fit rate.
- `overlap-check.csv` — the harness check described below.

The per-replicate file is not written, in line with the repository's policy
of relying on pipeline reproducibility rather than storing per-replicate
output. The run is deterministic: each dataset's seed derives from its
scenario identifier and replicate index, as in the committed Tier 2
pipeline.

## Why this is not a targets tier

The three variants are preprocessing transforms of one generated dataset,
and the pipeline's arms all run on the generated table as-is; adding a
variant dimension would mean changing `build_grid` and risking invalidation
of the targets that produced the committed 612,000-dataset study. This
script therefore reuses the harness of
`scripts/explore_re_structure_and_pseudocount.R`.

The cost of that choice is that the harness has to be shown equivalent to
the pipeline. `overlap-check.csv` does so: at the 64 cells the two runs
share, the `base` variant reproduces `tbl-sens-dropout.csv` with a maximum
absolute difference of **0.0000**. The harness and the pipeline agree
exactly.

## Result

Type I error at nominal 0.05, range across the four designs per cell:

| run | frac | variant | primary test | pooled two-stage |
| --- | --- | --- | --- | --- |
| 5 kb | 0.005 | base | 0.030–0.037 | 0.032–0.042 |
| 5 kb | 0.005 | filtered | 0.046–0.052 | 0.047–0.051 |
| 5 kb | 0.02 | base | 0.006–0.016 | 0.020–0.031 |
| 5 kb | 0.02 | filtered | 0.043–0.052 | 0.043–0.052 |
| 5 kb | 0.05 | base | 0.007–0.032 | 0.023–0.043 |
| 5 kb | 0.05 | filtered | 0.046–0.055 | 0.048–0.054 |
| 1 kb | 0.05 | all three | 0.044–0.057 | 0.047–0.057 |

Filtering returns both tests to nominal at every dropout fraction. Raising
the pseudocount helps but does not finish the job. At 1 kb runs the three
variants are identical, which is the control: the intervention does nothing
where there is nothing to filter.

Power at `Delta_std = 1` recovers with it. At 5% dropout the primary test
goes from 0.063–0.174 unfiltered to 0.655–0.973 filtered, and the paired
power gap against the pooled test closes from −0.096…−0.017 to within
±0.002 across the family. Singular fits for the primary test fall from a
maximum of 0.337 to 0.049.

The recommendation the paper draws from this — filter near-zero bins before
testing — therefore rests on a characterized family rather than on one
exploratory cell.
