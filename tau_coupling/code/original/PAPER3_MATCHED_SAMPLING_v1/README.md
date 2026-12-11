# Distribution-matched ALA comparison

Extract to /mnt/c/Wei/PBM and run in amber:

```bash
conda activate amber
cd /mnt/c/Wei/PBM
bash PAPER3_MATCHED_SAMPLING_v1/run_matched.sh
```

Return `paper3_matched_sampling_v1_out/MATCHED_SAMPLING_RETURN.zip`.

New output directory only. The shell accepts an optional output path. Use run.py directly with --csv, --model, --output to change input locations.

The model remains full-potential ff14SB ACE–ALA–NME in vacuum, k=100000, Reference, tolerance .005. No model is fitted to observed tau and no parameters are tuned. The question is whether binning/sample distributions explain the exact-corner mismatch, not whether force-field modifications can be optimized to match it.

Inside each of the 12 existing corner bins, calculate a 5x5 grid with spacing 2.5 degrees across the original +/-5 degree window. Each minimization starts from that corner's accepted precision minimum: no large torsion jumps. Sixteen additional cell midpoints per bin validate bilinear interpolation, for 492 minimizations total. Save all coordinates and node results. The model interpolation screen requires every node/check point to pass finite/bond/force RMS<=.01 and target error<=.05 degrees checks, and maximum midpoint interpolation error<=.01 degree. This threshold is an exploratory numerical review choice. Check-point errors are not mathematical bounds elsewhere. No automatic grid refinement is performed.

Compute interpolated predictions at every ALA residue's actual phi/psi in the same half-open bins as the prior atlas comparison. Average observed and predicted tau within each PDB/bin and then across PDBs. Thus both use identical sampling and weights. Calculate signed corner contrasts /4 and observed-minus-model contrasts. On supported regions with accepted interpolation, bootstrap PDBs 2000 times, using shared PDB multiplicities across corners, to obtain residual contrast intervals. The model itself is fixed; these intervals do not represent force-field uncertainty. PDB bootstrapping does not address homology dependence.

All comparisons remain post hoc exploratory. Capped vacuum minima differ from protein ensembles. This diagnostic removes one sampling mismatch approximately; it does not control protein context, refinement or homologous structures. One local starting minimum is used at grid points; previous multi-history convergence supports the corner minima but does not establish all interior minima are globally optimal. Failed numerical/interpolation screens invalidate the regional model comparison; the recorded raw interpolated means are diagnostic only.

Validation here: syntax, shell syntax, interpolation recovery of a bilinear synthetic surface at boundaries/interior. Actual OpenMM and full atlas unavailable locally; PC return required.
