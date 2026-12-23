# CovDecayAnalyzer

Coverage decay analysis around viral genome anchor positions, developed
for Human Cytomegalovirus (HCMV) TB40/E analyses of read coverage around
the lytic origin of replication (oriLyt) and at genome start and end
positions.

## What the package does

It bins and median-normalizes per-base coverage, fits a log-linear decay
slope against distance from an anchor you supply, and compares those
slopes across treatment groups with a linear mixed-effects model, testing
the distance-by-group interaction with a Kenward-Roger F and following up
with pairwise slope contrasts from emmeans.

It also asks whether the group difference is specific to that anchor,
by refitting at random genomic positions and comparing the observed F
to the null they produce.

## Installation

Not yet on Bioconductor. From GitHub:

```r
# install.packages("remotes")
remotes::install_github("CarlyBobak/CovDecayAnalyzer")
```

## Installation on an HPC cluster

Three things make source installs on HPC slow or prone to failure.

**Compile time.** The dependency tree pulls in `RcppEigen`, `stringi`
and `RcppArmadillo`. A full source build runs close to an hour. If your
cluster's module system provides an R built against Posit Package
Manager, use it. Otherwise set `HTTPUserAgent` and `repos` in
`~/.Rprofile` so the repository serves binaries. See
`inst/hpc-install-notes.md` for the template.

**Login vs compute node.** Compute nodes on many clusters have no
outbound internet. Install from the login node when binaries are
configured; it is mostly downloading. Use a compute node only when you
must compile and it has internet.

**Interrupted installs.** An interrupted install leaves `00LOCK-*`
directories that make later attempts fail with unrelated-looking
errors. Remove them before retrying.

Further notes on `BiocParallel`/`BH` version pinning, compiler
warnings, reproducing the manuscript's renv lockfile, and recovery from
a stuck install live in `inst/hpc-install-notes.md`.

## Input data

The package reads tab-delimited per-base coverage files. Required
columns are `position`, `unique_top_cov`, `unique_bot_cov`,
`redundant_top_cov`, and `redundant_bot_cov`. Any additional columns
are permitted and ignored.

Put the files wherever you want. A `coverage_file` column in your
sample metadata table says where each one is:

```r
meta <- data.frame(
    sample        = c("WT_1", "WT_2", "FV_1", "FV_2"),
    group         = c("WT",   "WT",   "FV",   "FV"),
    coverage_file = c(
        "/path/to/WT_1_coverage.tab",
        "/path/to/WT_2_coverage.tab",
        "/path/to/FV_1_coverage.tab",
        "/path/to/FV_2_coverage.tab"
    )
)
```

If your files come from breseq's mutation identification stage in the
standard layout (`<sample>/08_mutation_identification/Exported.coverage.tab`),
you can build the `coverage_file` column in one line with
`breseq_coverage_paths()`:

```r
meta$coverage_file <- breseq_coverage_paths(
    sample_names = meta$sample,
    base_dir     = "/path/to/breseq/output"
)
```

For anything else, fill in `coverage_file` however you like.

## Try it

Four simulated samples ship in `inst/extdata/`, with a strong group
difference in decay rate:

```r
library(CovDecayAnalyzer)

extdata_dir <- system.file("extdata", package = "CovDecayAnalyzer")
meta <- read.csv(
    file.path(extdata_dir, "sample_metadata.csv"),
    stringsAsFactors = FALSE
)
meta$coverage_file <- breseq_coverage_paths(meta$sample, extdata_dir)

combined <- load_all_samples(
    sample_metadata = meta,
    bin_size        = 100,
    genome_length   = 2000
)

plot_coverage_decay(combined, anchor_position = 1000, window = 1000)

res <- test_decay_slopes(combined, anchor_position = 1000)
res
```

## Example workflow

```r
library(CovDecayAnalyzer)

## Metadata with a coverage_file column
meta <- data.frame(
    sample = c("s1", "s2", "s3", "s4"),
    group  = c("A", "A", "B", "B")
)
meta$coverage_file <- breseq_coverage_paths(
    sample_names = meta$sample,
    base_dir     = "/path/to/breseq/output"
)

## Read and normalize
combined <- load_all_samples(
    sample_metadata = meta,
    bin_size        = 1000,
    genome_length   = 238080
)

## Set the anchor for YOUR reference assembly. There is no default.
##    oriLyt sits at a different coordinate in every HCMV assembly;
##    coordinates near 93000 derive from AD169 numbering (GenBank X17403)
##    and are wrong here. See oriLyt_anchor() for the verified registry.
anchor <- oriLyt_anchor("TB40E5_JPK_MS_man")   # 140000 bp

## Diagnostic per-sample slopes
slopes <- fit_decay_slopes(
    combined,
    anchor_position = anchor,
    window          = 50000
)
plot_decay_slopes(slopes)

## Group comparison (LMM + Kenward-Roger F)
res <- test_decay_slopes(
    combined,
    anchor_position = anchor,
    window          = 50000
)
res              # prints F, p, per-group slopes, pairwise contrasts
res$pairwise     # Tukey-adjusted pairwise slope contrasts

## Anchor-specificity test
sig <- test_decay_significance(
    combined,
    anchor_position = anchor,
    genome_length   = 238080,
    n_random        = 500,
    window          = 50000,
    exclude_radius  = 50000,
    seed            = 2026,
    BPPARAM         = BiocParallel::MulticoreParam(workers = 8)
)
sig                          # observed F, empirical p
plot_null_distribution(sig)
```

## Vignettes

Five, simplest first. All of them run on the simulated data that ships with
the package; none need data you do not have.

| Vignette | What it covers |
|:---|:---|
| `vignette("quickstart")` | Coverage files to a group test, in five steps |
| `vignette("intro")` | The full workflow, and how to decide whether to trust a result |
| `vignette("sample-size")` | How many samples per group. Read before the experiment |
| `vignette("choosing-a-test")` | The three alternative tests and when each applies |
| `vignette("null-distribution")` | The statistical methods in full |
| `vignette("window-rpm")` | Read depth at the anchor against the tail |

Each takes `package = "CovDecayAnalyzer"`. The `case-study/` directory holds
two further notebooks that reproduce a published analysis on real HCMV data;
that data is not in the repository, so those are records rather than
tutorials.

## Method summary

* Coverage normalization: median-scaling per sample followed by
  `log(x + epsilon)` transform.
* Group comparison: linear mixed-effects model
  `log_norm_cov ~ distance * group + (0 + distance_centered | sample)`
  fit by
  REML, with the `distance:group` interaction tested by the
  Kenward-Roger F statistic (Kenward & Roger 1997) using `lmerTest`
  (Kuznetsova et al. 2017) on top of `lme4` (Bates et al. 2015).
* Post-hoc contrasts: Tukey-adjusted pairwise slope contrasts via
  `emmeans::emtrends()` (Lenth 2024).
* Anchor specificity: empirical p-value comparing the observed F to a
  null of F-statistics from N random anchor positions, using the
  `(k+1)/(n+1)` continuity correction of Phipson & Smyth (2010).

## References

* Bates D, Machler M, Bolker B, Walker S (2015). Fitting linear
  mixed-effects models using lme4. *Journal of Statistical Software*
  67(1):1-48. doi:10.18637/jss.v067.i01
* Deatherage DE, Barrick JE (2014). Identification of mutations in
  laboratory-evolved microbes from next-generation sequencing data
  using breseq. *Methods in Molecular Biology* 1151:165-188.
  doi:10.1007/978-1-4939-0554-6_12
* Kenward MG, Roger JH (1997). Small sample inference for fixed
  effects from restricted maximum likelihood. *Biometrics*
  53(3):983-997. doi:10.2307/2533558
* Kuznetsova A, Brockhoff PB, Christensen RHB (2017). lmerTest package:
  Tests in linear mixed effects models. *Journal of Statistical
  Software* 82(13):1-26. doi:10.18637/jss.v082.i13
* Lenth RV (2024). emmeans: Estimated Marginal Means, aka Least-Squares
  Means. R package. https://CRAN.R-project.org/package=emmeans
* Phipson B, Smyth GK (2010). Permutation p-values should never be
  zero: calculating exact p-values when permutations are randomly
  drawn. *Statistical Applications in Genetics and Molecular Biology*
  9(1), Article 39. doi:10.2202/1544-6115.1585

## Authors

Carly Bobak (author, maintainer), Olivia Daigle, and Noelle Kosarek. Olivia
Daigle and Noelle Kosarek developed the original coverage decay analysis
pipeline this builds on.

## License

MIT, see `LICENSE`.

## Development

To work on the package source:

```r
install.packages(c("devtools", "roxygen2"))

devtools::document()   # regenerate NAMESPACE and man/*.Rd from roxygen tags
devtools::test()       # run tests/testthat/*
devtools::check()      # full R CMD check
devtools::install()    # install from the local checkout
```

To regenerate the simulated example data in `inst/extdata/`:

```r
setwd("/path/to/CovDecayAnalyzer")
source("inst/scripts/simulate_extdata.R")
```
