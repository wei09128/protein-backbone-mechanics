# Corrected-feature E1 sensitivity

Run after the current required checks finish:

```bash
cd /mnt/c/Wei/PBM
bash PBM_E1_CLEAN_SENSITIVITY_v1/run.sh
```

This fits the same 11-term nested Fourier/ridge models on the corrected blank-altloc export. The original per-entry train/validation/test assignments, refinement-program labels and resolution labels are included and retained. It does not rebuild MechLib, run MD, perform refinement or launch QM. Return the printed pbm_e1_clean.*.tar.gz.

The fitting/prediction functions are unchanged from the returned pbm_signal_vs_noise.py. The unused bfactor_ca input requirement is removed because the corrected export does not contain that column and the analysis never uses it. A provenance record checks the corrected feature hash and records the metadata/script hashes and context attrition. No new entry enters the original split; row sampling changes naturally when corrected rows differ. Entries that lose complete i-2 through i+2 context can drop out. Equal-PDB MSE and the original train-sample cap, seed, Fourier orders and ridge scaling remain unchanged.

This is a disclosed exploratory feature-policy sensitivity. Original per-entry splits do not provide sequence-group independence, and group/resolution surface differences remain observational. The existing resolution labels are preserved exactly, including the original program's bin boundaries; no stronger causal or physical claim follows from this rerun.

Builder checks: compilation, shell syntax, original metadata digest and AST identity of the five mathematical functions. Native full-data fitting has not run here because the full corrected export is on the user's PC. The wrapper uses one BLAS/OpenMP thread; runtime may be substantial. Original output is not overwritten.

The collected E6 inputs remain the four-torsion run without central omega fixed. They do not establish the planned omega-controlled E6 result; no new QM job is started by this kit.
