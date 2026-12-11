# Additional core checks

Extract under /mnt/c/Wei/PBM. Activate amber and run bash PBM_PAPER3_EXTRA_CHECKS_v1/run_extra.sh from /mnt/c/Wei/PBM. Requires numpy,pandas,sklearn. This package does not repeat the completion-v1 resolution/software runner; run that separately.

1. Window halfwidth3 and5degrees, same validated peptide grid, no extrapolation and no new minimizations. Halfwidth5 must reproduce original residual point contrasts. Halfwidth7 withheld: would need expanded model grid. Support minimum50residues20PDBs per corner; report incomplete sparse windows.
2. ALA-only additive/joint models, existing PDB split, training-only fit, validation harmonic/penalty selection and conditionalPDBbootstrap. Restrict target to ALA after validating the full atlas and partition. No test-driven selection. Does not claim ALA specificity or protein causality.
3. Historical homology-map coverage audit against actual atlaschains. If complete, new homology-grouped Fourier sensitivity using additive2–40/joint2–6 harmonics. No missing-chain singleton imputation. Resample test groups. This is an exploratory refit on a new group partition, not prospective confirmation. If coverage fails, run emits INCOMPLETE_NO_REFIT and skips homology fitting while preserving other results. Remote homology remains possible.

Outputs in a fresh directory; upload combinedRETURN_TO_CHAT.zip. Full atlas execution pending; synthetic Fourier test, syntax and interpolation tests are validated locally. AUDIT.md records historical G4/G5B definitions still missing, HB_energy claim disposition and archive classification. O_VAL57_ARCHIVE contains selected immutable original returns and hashes. No paper1 sealed endpoints are rerun or retuned.
