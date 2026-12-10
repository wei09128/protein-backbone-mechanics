# v1.1 correction

The first raw-feature run stopped before bootstrap because the new parser excluded abbreviated versions (e.g. 5.8), whereas the original script pads missing components with zero. Version 1.1 restores the exact original rule. All old/new/late memberships and all six historical version-contrast point estimates are now tested against the saved real-data structure table, in addition to synthetic checks. The thresholds, cohorts, reference surface, bootstrap method and hypotheses have not changed. The previous partial return remains archived.

# PBM required closing checks — 10 November 2026

Extract this folder into C:\Wei\PBM. Use the environment that ran the previous pandas/numpy/scipy RDD analyses (rnaseq_tools is suitable if these packages are installed).

```bash
cd /mnt/c/Wei/PBM
bash PBM_REQUIRED_CHECKS_v1_1/run.sh
```

Upload the printed pbm_required_checks.*.tar.gz. No refinement, MD or QM job is launched. The completed transmission reanalysis should not be rerun. Keep that original batch and its raw outputs. This script collects any completed reanalysis archive it finds (up to 64 MiB), old RDD results, small E6 completion records and signal-vs-noise source/summary files. It checks again after the new tests finish, so a reanalysis that finishes meanwhile can be included.

## Already recovered and checked; do not rerun

1. PBM_CLEAN_BENCHMARK_RESULTS_v1.tar.gz was already returned. Its target NPZ matches the clean next-Pro hash ef7b86b359c84492a0be791de52a1e64112a0153142b9f9f5a0417448d2731b1. Code/fit hashes, all saved structure/group MAE aggregates and 10,000-draw paired v2-minus-unsplit bootstrap intervals were independently reproduced. The raw heldout junction predictions were not reconstructed from this compact return. In this archive the column named v1 is matched clean unsplit, not released v1 used in MD.
2. pbm_matrix_4aqo.Xm1UFk.tar.gz was already returned. Initial target/sigma/model identities, all recorded source hashes, coordinate-based three-angle responses and matrix prediction were independently recomputed. The 76-site compensated prediction MAE is 0.03183 degrees, versus the identity baseline recorded in existing_checks/MATRIX_4AQO_REVIEW.json. Independent MTZ comparison is anchored to returned stock; original-input parity remains scoped to the previous native audit.
3. The resolution split of the build-2155 discontinuity has now run from supplied corrected grouped scores. Existing results are under existing_checks/resolution_rdd. At bandwidth 700 the composite jump estimates are 0.191, 0.242 and 0.310 across the three bands, but the lower-resolution-minus-atomic difference is 0.119 with 95% sequence-group bootstrap interval [-0.217, 0.505]. This is inconclusive about effect modification. Do not rerun this analysis or present significance in separate bands as a significant interaction.

## New checks executed on the existing corrected feature file

The required file is pbm_altloc_full_rdd_audit_v1/blank_only_geometry.csv.gz. Its exact hash is checked against the corrected RDD source e905f8b8202903978fc8d284e50511ab7aa6a9f22b29e86caffd5bce426bd52b. Headers, group labels, previous point estimates and source modules are included, so no user-entered paths to audit subfolders are needed. Optional explicit arguments are ROOT FEATURES in that order.

### Before-Gly falsification

The outcome is the mean residual before Gly minus other non-Pro junctions in the same structure. Separate pre-commit reference means are fitted by next-Gly identity, residue class and nearest 10-degree phi/psi node. Minimum reference-cell count is five; evaluation requires at least three before-Gly and 20 other non-Pro junctions. The same REFMAC old/new/late version definitions and CDL-era PHENIX calendar controls are used as for PTRANS. ACN, OCN, C-N and ACO are reported; none is divided by a dictionary shift or labeled transmission.

Next identity is inferred only when the next exported SOURCE ORDINAL index is exactly i+1 within the same structure/chain, the corrected C-N link is finite and <=1.8 A and the inferred next-Pro identity agrees with the existing is_pro_np1 flag. This follows the retained training QC's conservative adjacency approach. Source ordinal indices are not PDB residue numbers. Missing next rows are excluded; there is no gap filling or nearest-row inference. Coverage and disagreements are reported. This is a verified-context subset sensitivity, not an automatic stand-in for every original junction. A null estimate does not prove equivalence; intervals and power matter. A nonzero estimate raises a specificity question and is retained.

### Reference-surface uncertainty

The before-Pro analysis first reconstructs the original fixed-reference point estimates and must match both new-minus-old and late-minus-old estimates to numerical tolerance. It then fits the reference and evaluates the contrasts under the SAME positive exponential multiplier for every member of a sequence group. Thus structures shared by reference and evaluation retain their dependence. The fixed-reference comparison uses the identical draw weights, isolating the effect of allowing reference means to vary. Original reference support and evaluation structure masks remain fixed; positive weights avoid undefined empty cells in sparse reference regions.

These are explicitly Bayesian cluster-weight bootstrap sensitivity intervals, using 1,000 draws (seed 20261110), not new frequentist confidence intervals replacing the original grouped bootstrap. Filtering thresholds, classes and original MAD trimming are held fixed. Reference self-inclusion and observational confounding are not removed. Interval widening is not assumed: covariance can also narrow an interval. The same sensitivity is reported for the before-Gly placebo. Resolution-specific version/calendar contrasts and direct low-versus-high interactions are exploratory; small/empty groups return undefined intervals with valid-draw counts.

## Old versus corrected features / outstanding returns

compare_old.py looks for all immediate RDD result folders and writes candidate old-versus-corrected build-discontinuity estimates. Same code and same statistical settings are flagged; no convenient old run is silently selected. If no pre-correction result is found, it writes that missing-input status. Sample-derived-date DiD estimates are not promoted. This covers the natural-experiment sensitivity table; E1/E4 corrected-feature work requires their actual scripts and inputs and remains unresolved until collected records identify those runs.

collect_pending.py gathers small completion records, E6 constraints/input/optimized XYZ files and the final 100 lines of existing E6 logs. It does not infer successful omega-controlled E6 from an old convergence message. No MD rerun, solvent expansion, native REFMAC comparison or extra permutation analysis is scheduled by this kit.

## Scope and validation

Builder validation includes original fixed-reference point reconstruction on synthetic data, a known +2/+3 degree version contrast, source-mask and shared-group weighting checks, Python compilation and shell syntax. The new raw-feature tests cannot run in the builder environment because the full corrected feature export is not included in the returned archives. They execute on the existing user file. The resolution RDD, clean benchmark aggregate/bootstrap and raw matrix checks have actually run and are included. The return archive is also created on failure so the exact diagnostic can be reviewed. Large original features, PDB cache and trajectories are not copied.
