# CovDecayAnalyzer (development version, pre-0.1.0)

## New features

* `compute_window_rpm()` summarizes per-sample read depth, as reads per
  million library reads, in windows defined relative to the anchor. A narrow
  window at the anchor and wider windows further out separate a change in
  height at the anchor from a change in height in the tail, which a decay
  slope cannot do on its own. The window bounds are given relative to the
  anchor, and `anchor` accepts a reference name resolved through
  `oriLyt_anchor()` as well as a coordinate.
* `test_window_rpm()` compares groups within each window for the contrasts
  you name, and `plot_window_rpm()` draws the faceted summary with those
  comparisons annotated. Both default to every pairwise comparison, but
  naming the planned contrasts keeps the multiplicity correction tied to the
  question rather than to the number of groups present. A contrast naming a
  group absent from the data is dropped with a message, so one contrast list
  can be shared across a study.
* Both take `value`, which chooses the column compared and drawn. It
  defaults to `"mean_cov"`, the mean per-base depth, not to `"rpm"`. RPM
  corrects for depth only when the library size was counted on the same
  reads that produced the coverage; if a downsampling step came between,
  the denominator carries variation the numerator no longer has.
* A sample whose library size is missing or non-positive gets an `NA` rpm
  and a warning naming it, rather than failing the run. `mean_cov` and
  `approx_reads` are unaffected.
* `plot_window_rpm()` draws every bar the same grey unless `palette` names
  one. The groups are already on the x axis, and a colour key here can
  disagree with the decay plots, where `labels` may put the same group at a
  different palette position.
* `plot_window_rpm(by_window = TRUE)` returns a named list of one plot per
  window, each titled with the window name and carrying only that window's
  comparison rows, for figures whose panels are saved separately.
* These three functions are descriptive. They report depth and annotate
  comparisons; they do not test the decay hypothesis, and the package's
  simulation work does not characterize them. `test_decay_slopes()` remains
  the inferential procedure.
* `test_window_rpm()` and `plot_window_rpm()` take `labels`, a named vector
  mapping condition keys to display labels. It is applied to the group
  column and to `contrasts` together, so contrasts are named with the keys
  the data uses and the plot and the comparison table both come out in
  display space. Group order on the x axis follows the order of `labels`.
  Entries naming conditions absent from the dataset are ignored, so one
  vector can be shared across a study's analyses.
* The window RPM workflow is documented in `vignette("window-rpm")`.

## Behaviour changes

Two changes alter the results of existing code. Both replace a silent or
advisory path with one that acts or stops.

* `fit_decay_slopes()`, `test_decay_slopes()`, `test_decay_slopes_two_stage()`
  and `test_decay_slopes_kw()` gain `filter_low_coverage`, default `TRUE`:
  bins whose normalized coverage is below 0.05 of the sample median are now
  removed before fitting, and their number reported in a message. Previously
  they were kept and a warning suggested filtering. On the log scale such a
  bin is not a small value but a distant one, and it has high leverage on
  every fit containing it: in simulation, dropouts affecting 0.5% of bins
  drive the Type I error of the primary test down to 0.006, and removing them
  returns it to nominal across the dropout family. Because the departure
  begins at the smallest fraction examined, there is no range in which
  keeping the bins is safe. On clean data the filter costs at most 0.009 in
  power. Pass `filter_low_coverage = FALSE` for the previous behaviour.
  `null_distribution_F()` and `test_decay_significance()` take the argument
  too and apply it to the observed anchor and to every random-anchor refit,
  so the observed statistic and the null it is compared against are computed
  on the same footing. Either way the bins are reported once rather than
  once per refit.

* `anchor_position` is no longer ignored when `combined` already carries a
  `distance_from_anchor` column. It is now used, and a disagreement between
  the two is an error naming the anchor the stored column was built from.
  Code that computed distances once and then passed a different anchor
  downstream was silently measuring from the first; it will now stop.

## Corrections

* The documented oriLyt coordinate for HCMV was wrong. Several places gave
  93000 and attributed it to TB40/E; 93000 is AD169 numbering (GenBank
  X17403). In `TB40E5_JPK_MS_man` oriLyt is at 140000. `oriLyt_anchor()` is
  new and returns coordinates verified against coverage data.


* New: `calc_power()` returns the predicted power of the primary test for a
  standardized effect `Delta / tau_eff`, `n` samples per group and `G` groups.
  It is the power function that `calc_sample_size()` inverts, vectorized over
  the effect and `n` for power curves and grids.
* New: `filter_low_coverage_bins()` removes bins whose median-normalized
  coverage is below a minimum (default 0.05). `fit_decay_slopes()`,
  `test_decay_slopes()`, the two-stage and Kruskal-Wallis tests,
  `null_distribution_F()` and `test_decay_significance()` now warn when such
  bins enter a fit and point to the filter: bins at the `log(epsilon)` floor
  that sit at the same positions in every sample dominate log-linear slope fits
  and can remove the power of the mixed-model test.
* New: `test_decay_slopes_two_stage()` fits an ordinary least squares slope in
  each sample and tests the per-sample slopes across groups: a pooled-variance
  or Welch t test for two groups (`variant = "pooled"` or `"welch"`), and the
  classical one-way ANOVA with Holm-adjusted pairwise t tests for three or
  more. It takes the same input as `test_decay_slopes()`, including `window`,
  and is the parametric alternative to the mixed-effects test.
* New: `test_decay_slopes_kw()` applies the Kruskal-Wallis test with Dunn
  pairwise comparisons (Holm-adjusted) to the per-sample slopes, retained for
  reproducibility of analyses that used this route. Three variants:
  `"chisq_ungated"` (default; chi-square omnibus, Dunn comparisons always run),
  `"chisq_gated"` (Dunn comparisons only when the omnibus rejects) and
  `"perm_gated"` (permutation omnibus and permutation Dunn, exact when at most
  200,000 assignments and otherwise 20,000 random permutations; `seed` makes
  that case reproducible). With two groups and three samples per group the
  permutation omnibus cannot reject at 0.05, as its smallest p-value is 0.10.
* New: `test_decay_significance()` now returns an `arm_ratio` element, and
  `null_distribution_F()` attaches it as an attribute when `anchor_position` is
  supplied. `arm_ratio` is `min(a, L - a) / max(a, L - a)` for anchor `a` on a
  reference of length `L`, with each arm capped at `window` when a window is
  used. A message is emitted when it is below 0.3, where the random-anchor null
  is expected to be anticonservative at that geometry. `print()` shows it.
* Bug fix: `null_distribution_F()` and `test_decay_significance()` now drop a
  pre-computed `distance_from_anchor` column from the input, with a message.
  Previously they silently used it, so every random-anchor refit reused the
  observed distances and every null F-statistic equalled the observed one. `test_decay_slopes()` is unchanged and still accepts the column.
* Packaging: `pbkrtest` is now in `Imports` (it was in `Suggests`). The
  Kenward-Roger F test in `test_decay_slopes()` calls it through `lmerTest`, and
  fails without it. The `DESCRIPTION` text no longer carries stale claims about
  the tests or a reads-per-million feature (reads-per-million quantification is
  outside this package).
* New: sample size calculator for the primary decay-slope test.
  `compute_tau_eff()` converts between-sample slope SD, residual SD and the
  bin design to the effective slope SD; `calc_sample_size()` returns the
  smallest per-group n reaching a target power for a standardized effect
  `Delta / tau_eff`; `calc_sample_size_from_params()` composes the two. The
  power surface is a noncentral-F model fit to the simulation study and is
  well characterized at about 40 or more analysis bins per sample; below
  that, a message notes that it overestimates power.
* Breaking: `read_coverage_tab()`, `bin_coverage()`, `normalize_coverage()`
  and `load_sample_coverage()` are no longer exported. They are pipeline
  internals reached through `load_all_samples()`; call them with
  `CovDecayAnalyzer:::name()` if needed. Their help pages remain (marked
  internal), but their examples were removed.
* Cleanup: `.Rbuildignore` now excludes non-package top-level files and
  directories from the build.
* Breaking: `plot_sample()` argument order is now
  `plot_sample(combined, sample, ...)` for consistency with the other
  functions. `anchor_position` has no default, `window` defaults to `NULL`
  (whole-genome view), and `log_scale` defaults to `TRUE`.
* Bug fix: `plot_sample()` x-axis now shows distance from the anchor, as the
  label claims, rather than the raw genomic coordinate. It also plots
  `log_norm_cov` directly when `log_scale = TRUE`, the `palette` argument now
  takes effect, the subtitle describes the line actually drawn, and an unknown
  sample or a sample spanning several groups gives an informative error.
* Breaking (behavior): default plot palettes are now Okabe-Ito for
  colorblind-safe output (`plot_coverage_decay()`, `plot_decay_slopes()`,
  `plot_sample()`), and the observed-F line in `plot_null_distribution()` is
  Okabe-Ito vermillion (`"#D55E00"`). Brewer palette names are still accepted.
  Okabe-Ito supports at most eight groups.
* `null_distribution_F()` now returns a truncated vector with a warning when
  `n_random` exceeds the number of allowed anchor positions, replacing both an
  infinite loop (with `exclude`) and the cryptic base-R sampling error
  (`n_random > genome_length`).
* `null_distribution_F()` now attaches the number of dropped fits as an
  `"n_failed"` attribute, and `test_decay_significance()` returns it as
  `n_null_failed` and prints it, so fit failures are no longer silent.
* `test_decay_slopes()` now returns `singular` and `conv_code` in the
  `decay_test` object, and `print()` warns when the fit is singular or the
  optimizer did not report convergence.
* Breaking: `test_decay_slopes()` now errors, naming the group(s) and counts,
  when any group has fewer than two samples.
* Breaking: the default `exclude_radius` in `test_decay_significance()` is now
  `window` when a `window` is supplied (it was `0`), so random anchors no
  longer overlap the observed window; pass `exclude_radius = 0` for the old
  behavior.
* The `null_distribution_F()` documentation now describes the
  without-replacement anchor sampling accurately and frames `(k + 1) / (n + 1)`
  as a conservative convention rather than a direct Phipson-Smyth derivation.

# CovDecayAnalyzer 0.1.0

Initial development release. Full end-to-end workflow now available in
package functions with roxygen-generated documentation.

## Coverage input and normalization

The loading API is layout-agnostic: the sample metadata table carries a
`coverage_file` column with a direct path per sample, so the package
does not assume any particular on-disk directory structure. A separate
`breseq_coverage_paths()` helper is provided for the common case of
breseq output in the standard layout.

* `load_all_samples()` reads each sample's per-base coverage file (total
  coverage is the sum of the unique and redundant strand columns), bins it into
  fixed-width windows by mean coverage, median-normalizes each sample, and
  applies the `log(x + epsilon)` transform used by the decay model. It
  iterates over a metadata table with a `coverage_file` column, with error
  tolerance and optional parallelism via BiocParallel. The read, bin and
  normalize steps are internal.
* `breseq_coverage_paths()` builds the `coverage_file` column from a
  sample-name vector and a breseq output root directory. The only
  breseq-specific function in the package.

## Distance calculation and per-sample slopes

* `add_distance_from_anchor()` computes absolute distance from any
  anchor coordinate; supports the OriLyt, genome start, and genome end
  analyses in a single function.
* `fit_decay_slopes()` fits per-sample log-linear decay regressions
  as a diagnostic view.

## Formal group comparison

* `test_decay_slopes()` fits a linear mixed-effects model with a
  distance-by-group interaction, tested by the Kenward-Roger F
  approximation for small-sample inference. Returns per-group slope
  estimates and Tukey-adjusted pairwise contrasts via emmeans.

## Anchor specificity

* `null_distribution_F()` refits the mixed model at N random anchor
  positions to build a null distribution of interaction F-statistics.
* `empirical_pvalue()` computes the Monte Carlo `(k+1)/(n+1)`
  continuity-corrected p-value of Phipson & Smyth (2010).
* `test_decay_significance()` end-to-end wrapper combining the anchor
  fit with a random-anchor null distribution.

## Visualization

* `plot_coverage_decay()` LOESS-smoothed coverage vs distance by group.
* `plot_decay_slopes()` boxplot of per-sample decay slopes by group.
* `plot_null_distribution()` histogram of random-anchor null with
  observed F-statistic marked.
* `plot_sample()` coverage against distance from the anchor for one sample,
  with its fitted decay line.

## S3 classes

* `decay_test` (from `test_decay_slopes`) with `print()` method.
* `decay_significance` (from `test_decay_significance`) with `print()`
  method.
* `decay_two_stage` (from `test_decay_slopes_two_stage`) and `decay_kw`
  (from `test_decay_slopes_kw`), each with a `print()` method.

## Included data

* `inst/extdata/{A1,A2,B1,B2}/08_mutation_identification/Exported.coverage.tab`:
  four simulated coverage files matching breseq's schema, deliberately
  designed with a strong group difference in decay rate so example
  runs produce clearly interpretable results.
* `inst/extdata/sample_metadata.csv`: matching metadata table.
* `inst/scripts/simulate_extdata.R`: R recipe for regenerating the
  simulated dataset.

## Vignettes

* `intro`: end-to-end walkthrough of the pipeline on the shipped
  simulated data.
* `null-distribution`: methods reference covering the linear
  mixed-effects test and the random-anchor null distribution, with
  the assumptions, small-sample correction, and interpretation of
  observed-vs-null p-value combinations.
