# HCMV Case Study Data

Staged data for the CovDecayAnalyzer methods paper case study.

## Contents

- `coverage/`: per-sample `Exported.coverage.tab` files, renamed by
  biological group and replicate
- `summary/`: per-sample `summary.json` files from breseq, renamed the
  same way; carries total viral read counts and alignment statistics
  for quality control
- `manifest/sample_manifest.csv`: one row per sample linking the
  renamed file to source sample name, group, replicate, anchor
  position, genome length, and reference name
- `manifest/checksums.sha256`: SHA-256 checksums of every file in
  coverage/ and summary/ for integrity verification after transport

## Experimental design

Twenty samples, four groups, five replicates each. The groups match
Figure 3 of Longmire et al. 2026 (Proc. Natl. Acad. Sci. USA
123(34):e2618057123):

- `WT_DMSO`: wild-type HCMV, 0.1% DMSO vehicle control
- `WT_GCV`: wild-type HCMV, 1.6 uM ganciclovir
- `F412V_DMSO`: F412V exonuclease-mutant HCMV, 0.1% DMSO vehicle
- `F412V_GCV`: F412V exonuclease-mutant HCMV, 1.6 uM ganciclovir

All samples processed on MRC-5 fibroblasts at MOI 1, harvested at
96 hours post infection, sequenced on NextSeq 2000 paired-end.
Reference: TB40E5_JPK_MS_man, genome length 238080 bp. OriLyt anchor
at position 140000 bp.

## Source

Raw sequencing processed through the Goodrum lab breseq variant-
calling pipeline. Files copied from:
  /dartfs-hpc/rc/lab/B/BoscoG/Goodrum/Seq-data_2025/Output/
    Variant-Calling_non-human/Spring_2025_Archive/

In this archive, Exported.coverage.tab is at the breseq-native
location (08_mutation_identification/) rather than the usual
post-run data/ export directory.

## Reproducibility

File names in `coverage/` and `summary/` follow the pattern:
  <group>_rep<N>.<ext>

The source sample name is preserved in `sample_manifest.csv` for
provenance.

To verify file integrity after transport:
  cd hcmv_case_study_data && sha256sum -c manifest/checksums.sha256
