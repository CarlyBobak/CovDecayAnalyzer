# Installing CovDecayAnalyzer on an HPC cluster

Notes from getting this package onto a RHEL 8 cluster. They cover
binary repositories, where to run the install, two failures that are
easy to misdiagnose, pinning versions to match the manuscript, and
getting out of a stuck install.

This is one person's experience on one cluster, not a general guide.
Module systems, schedulers and site policies differ. Treat what follows
as a starting point.

## Why a source install is slow

The package itself has no compiled code. The cost is in the dependency
tree, which is 53 packages, 23 of them with compiled code. Most of the
time goes to `RcppEigen` and `stringi`. `lme4` lists `RcppEigen` under
`LinkingTo`, so it has to be installed even though only its headers are
used, and `stringi` arrives through `pbkrtest`. None of this can be
dropped. `lme4`, `lmerTest` and `pbkrtest` are what the primary test is
built from.

Before anything else, check whether your cluster already provides the
stack.

```bash
module avail R
module spider r-lme4
```

## Install binaries instead of compiling

Point R at a binary CRAN repository, which serves prebuilt Linux
packages instead of source. First identify the distribution:

```bash
. /etc/os-release; echo "$ID $VERSION_ID"
```

Then map it to the repository's identifier. The identifier is not
always the distribution's own name. On Ubuntu and Debian it is the
release codename. On Red Hat family systems it is not.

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
and only R built by Posit sets a usable one by default. Module systems
usually provide an R from a distribution package or built from source.
That R will be served source packages and will compile the entire tree
even with the repository set correctly.

Check both options are set before installing anything:

```bash
Rscript -e 'getOption("repos"); getOption("HTTPUserAgent")'
```

A user `~/.Rprofile` is skipped when R is started with `--vanilla`. It
is also overridden by a project-level `.Rprofile`, and by `renv`, which
manages `repos` itself.

The proof that it worked is in the install log. Each package should
report

```
* installing *binary* package 'RcppEigen' ...
```

If it says `*source*` instead, either the User-Agent is not set or the
identifier in the URL does not match the distribution.

Two limits remain even with binaries. The binaries are CRAN only, so
`BiocParallel` still builds from source, though its compiled component
is small. And not every CRAN package is built for every distribution
and R version. A portable `manylinux` build is available for
distributions not served directly.

## Where to run the install

Compiling `RcppEigen` peaks at a few GB of memory. Under a login node's
memory cap it swaps, which is the usual reason an install appears to
stall for half an hour.

```bash
srun --mem=8G --cpus-per-task=4 --time=1:00:00 --pty bash
```

Setting `Ncpus` above parallelizes across packages and is worth doing.
Parallel `make` within a package is not. The slow file is a single
translation unit, so `-j` does nothing for it.

But two things cut the other way. When binaries are working there is
almost nothing to compile, so a login node is a reasonable place to
install. It is downloading and unpacking, not building. And compute
nodes on many clusters have **no outbound internet**. A download
started there fails with `All download methods failed` however correct
the repository configuration is. If that happens, install from the
login node and reserve the compute node for the analysis itself.

## Two failures that look like something else

### BiocParallel fails to compile against recent BH

`BH` 1.93.0-1 ships Boost 1.93, which changed a `construct_n`
signature. `BiocParallel` carries a patched header set targeting Boost
1.87, so the build dies with `mismatched types 'SegmentManager*' and
'long unsigned int'`. `BiocParallel` 1.44.0 in Bioconductor 3.22
carries the same patch, so moving to a newer Bioconductor release does
not help. Install a `BH` that works, then `BiocParallel`, then
everything else:

```bash
Rscript -e 'install.packages("BH", repos = "https://packagemanager.posit.co/cran/__linux__/centos8/2026-10-15"); packageVersion("BH")'
Rscript -e 'install.packages("BiocManager"); BiocManager::install("BiocParallel", update = FALSE, ask = FALSE)'
```

`BH` 1.90.0-1 and 1.87.0-1 both work. Pass `upgrade = "never"` to later
installs to prevent 1.93 from being pulled back in.

### A stale lock makes healthy packages look broken

An interrupted install leaves `00LOCK-<package>` behind, and every
package downstream of the locked one then fails too. The symptom is a
list of unrelated failures:

```
installation of 4 packages failed:
  'RcppArmadillo', 'forecast', 'doBy', 'pbkrtest'
```

That is one lock on `RcppArmadillo`, not four broken packages.
`pbkrtest` imports `doBy`, which imports `forecast`, which links to
`RcppArmadillo`. Clear the locks and re-run before investigating
anything else. See *Recovering from an interrupted install* below.

Install dependencies with the default, or explicitly first. Passing
`dependencies = TRUE` to `install_local()` or `install_github()` pulls
`Suggests` recursively and drags in packages this one never loads.

## If binaries are unavailable

Lower the optimization level for the one-time build:

```bash
mkdir -p ~/.R
printf 'CXXFLAGS = -O1 -g0 -pipe\nCXX17FLAGS = -O1 -g0 -pipe\n' >> ~/.R/Makevars
```

Remove those lines once the install finishes. They apply to every
package built afterwards, and `lme4` compiled at `-O1` makes every
model fit slower.

## Reproducing the manuscript's package versions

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
replaces the user one. The `repos` set in `~/.Rprofile` is not in
effect inside an renv project.

For ordinary analysis, current versions are fine. The test suite passes
against them. Use the lockfile when a result is going next to a
published figure.

## Compiler warnings are expected

A source install prints pages of `-Wignored-attributes` warnings naming
`Eigen` template types and `fastLm.cpp`. They come from Eigen's
vectorized types under GCC. Every `RcppEigen` build produces them and
they do not indicate a problem.

To tell a slow compile from a stalled one, check that the compiler is
still using CPU:

```bash
ps -u $USER -o pid,etime,pcpu,rss,comm | grep cc1plus
```

Near 100% CPU means it is working. Near zero, with resident memory in
the gigabytes, means it is swapping.

## Recovering from an interrupted install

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
