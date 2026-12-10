# Restraint imprint (Chen & Lu, submitted to Nature Communications)

Code, frozen specifications, the evidence ledger, library files, registered predictions and results for
"The restraint imprint: how crystallographic refinement shapes deposited protein geometry".
Every number in the manuscript traces to `ledger/EVIDENCE_LEDGER_v3_54.md`; every registered analysis checks its
specification's SHA-256 before reading data. Table S16 of the Supporting information lists the frozen identities.

## Libraries in this paper
- **MechLib (v2)**: `library/mechlib_v2_training_targets.npz` (SHA-256 ef7b86b3...) with χ1 conditioning for
  N–Cα–Cβ and C–Cα–Cβ (`library/mechlib_chi1_model.npz`, 6210897c...). "MechLib" in the paper always means v2.
- **De-imprinted v3**: v2 with Cα–C–N, O–C–N and Cα–C–O refitted after correcting for refinement transmission
  (`results/mechlib_v3/MECHLIB_V3_TARGETS.npz`, 8404d010...). Released as a correction, not a replacement: the
  referees found its Cα–C–N strength consistent with protein crystals but not with an isolated peptide in water.

## Contents
- `manuscript/` manuscript and SI sources, build script, figures and the built .docx files.
- `ledger/` evidence ledger (current v3.54; v3.32 kept) and `DECISIONS.md`.
- `specs/` frozen specifications and amendments (QM: QM_CONFIRMATORY_SPEC v1.0, amendment QC5, workstation/cluster
  split QC11; M4 protocol with amendment A2; atomic-resolution referee; B30 diagnostic; de-imprint; library build).
- `kits/` analysis code as run, as zip archives or folders, each with its own README and checksums.
- `results/` returned results: atomic-resolution referee, B30 diagnostic, confirmatory QM (per-case status files,
  final geometries, scorer output and the post hoc exclusion check), M4 MD/NMR scores, and the earlier analyses.
- `registered_predictions/PREDICTIONS.tsv` swap forecast frozen before refinement (8b3f6277...).
- `reserve_split/` structures set aside for future environment-resolved work (decision DEC5).
- `analysis/` the analyses behind Figures 1-3, as run:
  - `controlled_response/` complete signed-response run records for 4AQO and 4YCA (per-structure values and matrix
    code for all 19 structures are in `kits/PBM_SWAP_v1` and `kits/PBM_REFMAC_RESPONSE_v1/inputs/PHENIX_STRUCTURE_VALUES.tsv`);
  - `archive/` PHENIX adoption and CCP4 2018 analyses (RDD, DiD, event study, family trends, PTRANS) and the closing
    checks with per-structure scores and headers;
  - `clean_benchmark/` training rebuild (5,926 training chains), held-out scoring (1,295 structures with components
    and refinement strata), E1 context prediction and the clean benchmark results;
  - `LARGE_FILES.tsv` files too large for GitHub, by size and SHA-256 (available from the authors).
- `diagnostics/` exploratory analyses that decide nothing (QM design simulation, v3 shrinkage, potential-shape screen).
- `SHA256SUMS.txt` checksums of every file here.

Diffraction data and coordinates are from the Protein Data Bank under their original identifiers. Raw refinement
outputs, QM wavefunctions and MD trajectories are not stored here because of size.
