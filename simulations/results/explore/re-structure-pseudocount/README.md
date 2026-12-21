# Exploratory run: random-effects structure and the pseudocount

Produced by `simulations/scripts/explore_re_structure_and_pseudocount.R`,
run at `R = 1000` over ten cells on 2026-12-14. Written up in
`paper/memo-2026-12-14-re-structure-and-pseudocount.md`; the results are
reported in the paper's Results with the "exploratory" label.

`summary.csv` holds every number the paper cites: one row per
(family, G, n, Delta_std, variant, arm, metric) with the rejection rate, its
Clopper-Pearson interval, the paired difference against the pooled two-stage
test, and the singular-fit rate.

The per-replicate file is not committed. It is 3.5 MB, which is out of line
with the other directories under `results/explore/` and with the repository's
policy of relying on pipeline reproducibility rather than storing
per-replicate output. Regenerate it with

    cd simulations
    Rscript scripts/explore_re_structure_and_pseudocount.R 1000

which writes both `replicates.csv` and `summary.csv` here. The run is
deterministic: each dataset's seed is derived from its scenario identifier
and replicate index, as in the committed Tier 2 pipeline. It needs the
`simulations/` renv library restored first (`renv::restore()`); the committed
lockfile names 100 packages.

This run is not part of the committed Tier 2 study. Its `lmm` and
`two_stage_pooled` arms reproduce the committed Tier 2 values exactly at the
overlapping cells, which is the check that the harness matches the pipeline.
