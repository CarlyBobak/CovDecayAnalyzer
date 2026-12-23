# CovDecayAnalyzer

Coverage decay analysis around viral genome anchor positions, developed
for Human Cytomegalovirus (HCMV) TB40/E analyses of read coverage around
the lytic origin of replication (OriLyt) and at genome start and end
positions. The methods generalize to any linear reference genome with a
defined anchor coordinate.

## What the package does

Given per-base sequencing coverage input, the package:

1. Bins and median-normalizes coverage per sample.
2. Fits log-linear decay slopes with distance from a user-supplied
   anchor position (OriLyt, genome start, genome end, or arbitrary
   coordinate).
3. Compares slopes across treatment groups using a linear mixed-effects
   model with a Kenward-Roger small-sample F test for the
   distance-by-group interaction, and pairwise slope contrasts via
   emmeans.
4. Assesses whether the observed group difference is stronger than
   would be expected at a random genomic position by building a null
   distribution of interaction F-statistics from random anchors and
   reporting an empirical p-value.

## Installation

Not yet on Bioconductor. From GitHub:

```r
# install.packages("remotes")
remotes::install_github("CarlyBobak/CovDecayAnalyzer")
```

## Installation on an HPC cluster

Installing from source on a cluster compiles a lot of C++ and can take
the better part of an hour. The package itself has no compiled code; the
cost is in the dependency tree, which is 53 packages, 23 of them with
compiled code. Most of the time goes to `RcppEigen`, which `lme4` lists
under `LinkingTo` and which must therefore be installed even though only
its headers are used, and to `stringi`, which arrives through
`pbkrtest`. None of it is removable: `lme4`, `lmerTest` and `pbkrtest`
are the primary test.

Throughout this section, blocks marked `bash` are typed at the shell
prompt and blocks marked `r` at the R console (`>`). `Rscript` is a
shell command: it starts R, runs the code it is given, and exits.

Before anything else, check whether your cluster already provides the
stack. A site library beats everything below.

```bash
module avail R
module spider r-lme4
```

### Install binaries instead of compiling

This is the one change worth making. Point R at a binary CRAN
repository, which serves prebuilt Linux packages instead of source.
First identify the distribution:

```bash
. /etc/os-release; echo "$ID $VERSION_ID"
```

Then map it to the repository's identifier, which is not always the
distribution's own name. On Ubuntu and Debian it is the release
codename; on Red Hat family systems it is not:

| Distribution | Identifier |
|:---|:---|
| Ubuntu 22.04 / 24.04 | `jammy` / `noble` |
| Debian 12 / 13 | `bookworm` / `trixie` |
| RHEL 8, Rocky 8, Alma 8 | `centos8` |
| RHEL 9, Rocky 9, Alma 9 | `rhel9` |
| SLES 15 SP6+ | `opensuse156` |
| anything else, glibc 2.28+ | `manylinux_2_28` |

The authoritative list, including which identifiers currently have
binaries, is the setup page at <https://packagemanager.posit.co>.

Then, in `~/.Rprofile` on the cluster, substituting your identifier:

```r
options(
  repos = c(P3M = "https://packagemanager.posit.co/cran/__linux__/centos8/latest"),
  HTTPUserAgent = sprintf(
    "R/%s R (%s)",
    getRversion(),
    paste(getRversion(), R.version$platform, R.version$arch, R.version$os)
  ),
  Ncpus = 8
)
```

The `HTTPUserAgent` line is not optional on a cluster. The repository
decides whether to serve a binary or source from the User-Agent header,
and only R built by Posit sets a usable one by default. An R from a
distribution package or built from source, which is what module systems
usually provide, will be served source packages and compile the entire
tree despite the repository being set correctly.

Confirm both options are live before installing anything:

```bash
Rscript -e 'getOption("repos"); getOption("HTTPUserAgent")'
```

A user `~/.Rprofile` is skipped when R is started with `--vanilla`, is
overridden by a project-level `.Rprofile`, and is overridden by `renv`,
which manages `repos` itself.

The proof that it worked is in the install log: each package should
report

```
* installing *binary* package 'RcppEigen' ...
```

If it says `*source*` instead, either the User-Agent is not set or the
identifier in the URL does not match the distribution.

Two limits remain even when it is working. The binaries are CRAN only,
so `BiocParallel` still builds from source, though its compiled
component is small. And not every CRAN package is built for every
distribution and R version. A portable `manylinux` build is available
for distributions not served directly.

### Build on a compute node, not a login node

Compiling `RcppEigen` peaks at a few GB of memory. Under a login node's
memory cap it swaps, which is the usual reason an install appears to
stall for half an hour.

```bash
srun --mem=8G --cpus-per-task=4 --time=1:00:00 --pty bash
```

Setting `Ncpus` above parallelizes across packages and is worth doing.
Parallel `make` within a package is not: the slow file is a single
translation unit, so `-j` does nothing for it.

Two caveats pull the other way. When binaries are working there is
almost nothing to compile, so a login node is a reasonable place to
install: it is downloading and unpacking, not building. And compute
nodes on many clusters have **no outbound internet**, so a download
started there fails with `All download methods failed` however correct
the repository configuration is. If that happens, install from the
login node and reserve the compute node for the analysis itself.

### Known installation blockers

Two failures that look like something else.

**`BiocParallel` fails to compile against recent `BH`.** `BH` 1.93.0-1
ships Boost 1.93, which changed a `construct_n` signature.
`BiocParallel` carries a patched header set targeting Boost 1.87, so
the build dies with `mismatched types 'SegmentManager*' and 'long
unsigned int'`. `BiocParallel` 1.44.0 in Bioconductor 3.22 carries the
same patch, so moving to a newer Bioconductor release does not help.
Install a `BH` that works, then `BiocParallel`, then everything else:

```bash
Rscript -e 'install.packages("BH", repos = "https://packagemanager.posit.co/cran/__linux__/centos8/2026-10-15"); packageVersion("BH")'
Rscript -e 'install.packages("BiocManager"); BiocManager::install("BiocParallel", update = FALSE, ask = FALSE)'
```

`BH` 1.90.0-1 and 1.87.0-1 both work. Pass `upgrade = "never"` to
later installs so nothing quietly restores 1.93.

**A stale lock makes healthy packages look broken.** An interrupted
install leaves `00LOCK-<package>` behind, and every package downstream
of the locked one then fails too. The symptom is a list of unrelated
failures:

```
installation of 4 packages failed:
  'RcppArmadillo', 'forecast', 'doBy', 'pbkrtest'
```

That is one lock on `RcppArmadillo`, not four broken packages:
`pbkrtest` imports `doBy`, which imports `forecast`, which links to
`RcppArmadillo`. Clear the locks and re-run before investigating
anything else. See *Recovering from an interrupted install* below.

That chain is also why the dependency tree is so heavy. A
time-series forecasting package and a linear algebra backend are hard
requirements of a Kenward-Roger test, by way of `doBy`.

Install dependencies with the default, or explicitly first. Passing
`dependencies = TRUE` to `install_local()` or `install_github()` pulls
`Suggests` recursively and drags in packages this one never loads.

### If binaries are unavailable

Lower the optimization level for the one-time build:

```bash
mkdir -p ~/.R
printf 'CXXFLAGS = -O1 -g0 -pipe\nCXX17FLAGS = -O1 -g0 -pipe\n' >> ~/.R/Makevars
```

Remove those lines once the install finishes. They apply to every
package built afterwards, and `lme4` compiled at `-O1` makes every
model fit slower.

### Reproducing the manuscript's package versions

`simulations/renv.lock` records the exact versions every published
number was computed with, including `lme4` 1.1-37, `emmeans` 1.11.2-8
and `pbkrtest` 0.5.5 under R 4.5.1. A fresh install today gets
considerably newer versions of the first two.

Restoring that lockfile on another machine is harder than it looks, and
is only worth attempting when numbers must match the paper exactly:

- The lockfile is a snapshot of one library accumulated over time, so
  no single dated CRAN snapshot supplies all of it. Some versions are
  older than any given snapshot and some are newer, and the ones that
  are newer cannot be fetched from the CRAN archive at all.
- It is the lockfile of the *simulations* project, so it carries
  `targets` and `igraph`. `igraph` needs the `glpk-devel` system
  library, which usually means an administrator.
- renv's own pinned version may not exist in the snapshot being used.

Restore only what the package imports, which avoids all three:

```bash
export RENV_CONFIG_REPOS_OVERRIDE="https://packagemanager.posit.co/cran/__linux__/centos8/<date>"
Rscript -e 'renv::restore(packages = c("lme4","lmerTest","pbkrtest","emmeans",
                                       "data.table","tibble","ggplot2","BiocParallel"))'
```

`RENV_CONFIG_REPOS_OVERRIDE` is needed because a project `.Rprofile`
replaces the user one, so the `repos` set in `~/.Rprofile` is not in
effect inside an renv project.

For ordinary analysis, current versions are fine: the test suite passes
against them. Use the lockfile when a result is going next to a
published figure.

### Compiler warnings are expected

A source install prints pages of `-Wignored-attributes` warnings naming
`Eigen` template types and `fastLm.cpp`. They come from Eigen's
vectorized types under GCC, appear in every `RcppEigen` build, and are
not a sign of a problem. To tell a slow compile from a stalled one,
check that the compiler is still using CPU:

```bash
ps -u $USER -o pid,etime,pcpu,rss,comm | grep cc1plus
```

Near 100% CPU means it is working. Near zero, with resident memory in
the gigabytes, means it is swapping.

### Recovering from an interrupted install

Interrupting a source install leaves a lock directory behind, and the
next attempt fails with `ERROR: failed to lock directory`. Clear them
before retrying.

Interrupting the install returns you to the R console, so quit R first.
At the `>` prompt:

```r
.libPaths()[1]      # note this path
q(save = "no")
```

Then, at the shell prompt, using the path printed above:

```bash
ls -d /path/to/library/00LOCK* 2>/dev/null && rm -rf /path/to/library/00LOCK*
```

Packages that finished installing before the interruption are kept and
are skipped on the next attempt, so nothing is lost by stopping a slow
build and restarting it with binaries configured.

## Input data

The package reads tab-delimited per-base coverage files. Required
columns are `position`, `unique_top_cov`, `unique_bot_cov`,
`redundant_top_cov`, and `redundant_bot_cov`. Any additional columns
are permitted and ignored.

The package does not assume any particular on-disk layout. You tell
it where each sample's file lives via a `coverage_file` column in
your sample metadata table:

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

For any other tool or layout, populate `coverage_file` however you
like (`list.files()`, `file.path()`, a lookup table, etc.).

## Trying the pipeline on shipped example data

The package ships four simulated samples in `inst/extdata/` with a
deliberately strong group difference in decay rate, so a first-time
user can verify the pipeline works end-to-end before pointing it at
real data:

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

## Visual: two clearly separated decay curves
plot_coverage_decay(combined, anchor_position = 1000, window = 1000)

## Formal test: strongly significant distance x group interaction
res <- test_decay_slopes(combined, anchor_position = 1000)
res
```

## Minimal example on real data

```r
library(CovDecayAnalyzer)

## 1. Build metadata with a coverage_file column
meta <- data.frame(
    sample = c("s1", "s2", "s3", "s4"),
    group  = c("A", "A", "B", "B")
)
meta$coverage_file <- breseq_coverage_paths(
    sample_names = meta$sample,
    base_dir     = "/path/to/breseq/output"
)

## 2. Read and normalize
combined <- load_all_samples(
    sample_metadata = meta,
    bin_size        = 1000,
    genome_length   = 238080
)

## 3. Set the anchor for YOUR reference assembly. There is no default.
##    oriLyt sits at a different coordinate in every HCMV assembly;
##    coordinates near 93000 derive from AD169 numbering (GenBank X17403)
##    and are wrong here. See oriLyt_anchor() for the verified registry.
anchor <- oriLyt_anchor("TB40E5_JPK_MS_man")   # 140000 bp

## 4. Diagnostic per-sample slopes
slopes <- fit_decay_slopes(
    combined,
    anchor_position = anchor,
    window          = 50000
)
plot_decay_slopes(slopes)

## 5. Formal group comparison (LMM + Kenward-Roger F)
res <- test_decay_slopes(
    combined,
    anchor_position = anchor,
    window          = 50000
)
res              # prints F, p, per-group slopes, pairwise contrasts
res$pairwise     # Tukey-adjusted pairwise slope contrasts

## 6. Anchor-specificity test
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
| `vignette("intro")` | The full workflow, and the checks that decide whether a result is reportable |
| `vignette("sample-size")` | How many samples per group. Read before the experiment |
| `vignette("choosing-a-test")` | The three alternative tests and when each applies |
| `vignette("null-distribution")` | The statistical methods in full |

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
pipeline on which this package is built.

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
