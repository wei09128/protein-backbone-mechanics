# τ coupling: analyses for the revised paper

Chen & Lu, "A sampling-matched test of whether local peptide mechanics explains protein backbone bond-angle coupling"
(PROTEINS, in revision). Formerly Paper III, merged with Paper I. Manuscript files: `../manuscript/tau_coupling/`;
figures and the October 2026 source-data package: `../figures_and_supplementary_material/tau_coupling/`.
This folder holds everything added for the revision. Reviewer correspondence is not posted.

| Folder | Contents |
|---|---|
| `code/` | Analysis and figure code (Python; OpenMM 8.5-8.6 for the peptide models). `PBM_REVISION_GPU_v1.zip` is the umbrella-sampling kit; `original/` holds the October 2026 kits, byte-identical to the archived runners |
| `results/` | Tables behind every revised figure and SI table (CSV/JSON/NPZ); `umbrella/<model>/` the umbrella analyses with their own `SHA256SUMS.txt` |
| `si_tables/` | Supporting Information Tables S4-S9 as CSV (Table S1 is in `specs/`); S5-S9 built from `results/` by `code/build_si_tables.py` |
| `specs/` | Repulsion pairs (Table S1), the structure-class cohort specification, the list of OPC windows rerun from fresh starts |
| `umbrella_windows/` | Raw umbrella windows: per-frame φ, ψ and τ for ACE-ALA-NME at 300 K, 108 windows × 10 ns per model (`win_*.npz`) |

## Where each result comes from

| Paper item | Results | Code |
|---|---|---|
| Fig. 2 (held-out atlas prediction; panel I gain by density quartile) | `r21_bins_with_local.csv`, `partition_v1_60_20_20.csv` | `r21_boundary.py`, `fig2_rebuild.py` |
| Fig. 3A–F (τ and contrast maps, alanine atlas vs peptide) | `ala_atlas_maps.npz`, `fullmap_ff14sb_vac.csv`, `mapstats_ALA_ff14sb_vac.csv` | `ala_maps.py`, `gridrun.py`, `fig3_maps_repulsion.py` |
| Fig. 3G (weakened repulsion; values from the October 2026 package) | `repulsion_contrasts.csv` | `fig3_maps_repulsion.py` |
| Table S6 (local contacts and coupling) | `local_contacts_ff14sb_vac.csv`, `steric_coupling_centres.csv` | `local_contacts.py`, `steric_coupling.py` |
| Fig. S3 (restraint strength: τ at the reached torsions is k-invariant) | `kscan_raw.csv`, `kscan_summary.csv` | `kscan.py`, `fig_kscan.py` |
| Fig. 4 (matched protein vs ff14SB vacuum) | `matched_ff14sb_vac_*.csv`, `matched_nodes_ff14sb_vac.csv` | `gridrun.py`, `matched_stats.py` |
| Table S2 within-entry rows (two-way fixed effects: entry + corner) | `matched_fe_check_ff14sb_vac.csv` | `matched_fe_check.py` |
| Fig. 5, Table S7 (ten models: six minimized, four at 300 K) | `Figure5_source_data.csv`, `matched_<model>_*.csv`, `umbrella/<model>/matched_md_*` | `gridrun.py`, `matched_residues.py`, `analyze_umbrella.py`, `fig6_models.py` |
| Table S5 (Fourier basis and coefficients) | `Table_S_Fourier_coefficients.csv` | `fourier_export.py` |
| Table S8 (umbrella corner contrasts and convergence) | `umbrella/<model>/fit.json`, `corner_contrasts.csv`, `overlap_windows.csv` | `gpu_umbrella.py`, `analyze_umbrella.py`, `umbrella_diagnostics.py` |
| Table S9 (cryo-EM, NMR, AlphaFold DB; amyloid counted) | `r22_*_summary.csv`, `r22_*_unitmeans.csv` (unit lists), `amyloid_*.csv` | `r22_cohorts.py`, `r22_analyze.py`, `r22_amyloid_*.py` |
| Fig. 1 (definitions; window counts) | `fig1_window_counts.csv`, `FIG1_ORIGINAL_RERUN_VERIFICATION.json` | `fig1_definitions.py`, `verify_fig1_original.py` |

Notes. The ff19SB/OPC primary set replaces 24 β/PPII windows with fresh-start reruns (`umbrella/ff19sb_opc_repl/`;
first run kept as `umbrella/ff19sb_opc/`, diagnostic only). Scripts were run in an analysis sandbox and keep its paths:
`/home/claude/p3pkg/` is the unpacked `../figures_and_supplementary_material/tau_coupling/tau_coupling_2026-10_submission_package.zip`,
`/home/claude/rev/scripts` is `code/`, and `data/atlas_prepared.csv.gz` is the residue atlas (frozen atlas identifiers
and checksums in the paper's Methods; the full atlas is not posted). `fig2_rebuild.py` crops the submitted Figure 1
image, which is not posted. Everything here is listed with SHA-256 in `SHA256SUMS.txt`.
