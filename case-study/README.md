# HCMV case study

Re-analysis of Figure 3D/E of Longmire et al. 2026 (Proc. Natl. Acad. Sci. USA
123(34):e2618057123, doi:10.1073/pnas.2618057123) with CovDecayAnalyzer.

These notebooks need the 20 coverage files, which are not in the repository
(see below). They are records of a real-data analysis, not an introduction to
the package: for that, read the package vignettes, starting with
`vignette("quickstart", package = "CovDecayAnalyzer")`. The sample size
calculator is documented on shipped data in
`vignette("sample-size", package = "CovDecayAnalyzer")`.

- `hcmv-case-study-recovery.Rmd`: the recovery notebook. Knit it to
  regenerate every table and figure.
- `hcmv-sample-size-tutorial.Rmd`: a second tutorial that estimates the
  sample size calculator's inputs from the pilot data, checks the predicted
  power against random subsets of the real replicates, and tabulates and plots
  the samples per group needed over a grid of effect sizes.
- `run_case_study.R`: standalone script that writes per-definition tables and
  figures to `results/` (not tracked; regenerated on demand).
- `hcmv_case_study_data/manifest/`: sample manifest and SHA-256 checksums for
  the 20 coverage files (tracked). `hcmv_case_study_data/README.md` describes
  the experimental design.

## The data are not in the repository

The 20 breseq `Exported.coverage.tab` files (about 134 MB) and their
`summary.json` files are not committed. To run the notebook, place them so
that the layout is

```
case-study/hcmv_case_study_data/
    coverage/<group>_rep<N>.coverage.tab
    summary/<group>_rep<N>.summary.json
    manifest/sample_manifest.csv
    manifest/checksums.sha256
```

and verify them with

```
cd "case-study/hcmv_case_study_data" && shasum -a 256 -c manifest/checksums.sha256
```

The notebook loads the development tree of the package with
`devtools::load_all()`, so run it from within the repository.

## Running

```
Rscript -e 'rmarkdown::render("case-study/hcmv-case-study-recovery.Rmd")'
Rscript -e 'rmarkdown::render("case-study/hcmv-sample-size-tutorial.Rmd")'
Rscript "case-study/run_case_study.R"
```
