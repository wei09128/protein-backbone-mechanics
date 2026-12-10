# One clean matched rebuild

The models are already fitted from the uploaded geometry audit. Extract into `/mnt/c/Wei/PBM` and run the next benchmark.

```bash
cd /mnt/c/Wei/PBM
bash PBM_CLEAN_REBUILD_v1/rescore.sh
```

Return `PBM_CLEAN_BENCHMARK_RESULTS_v1.tar.gz`. The results directory must be new. The scorer uses the original frozen blank-altloc fresh-cohort geometry and retains its input-hash, QC-denominator, common-coverage, sequence-group weighting and bootstrap checks. It evaluates the same three original benchmark endpoints. Full-term refinement and MD validation are subsequent endpoints.

## Models and cohort

- Matched unsplit baseline, using the retained cohort and corrected geometry policy.
- Next-Pro-conditioned v2, fitted to the same input rows with the same term definitions and numerical rules.

There are 5,926 exact retained chain keys in the pre-2020 training subset, 1,224,328 source rows and 1,119,095 primary-eligible junctions. The final retained-chain manifest is bundled. All 12 term grids are exported. Gly CB terms are omitted from fitting; atoms without required blank-altloc coordinates yield missing values and are excluded term by term. Sparse pre-Pro nodes fall back to the matched unsplit node.

Both models require ten observations for a residue/bin mean. The pooled-bin fallback also requires ten; otherwise it uses the global training mean. Requiring support in the pooled fallback is an explicit change from the older fit. Both models use the same periodic Catmull-Rom interpolation at bin centers. The unsplit versus next-Pro conditioning is the intended contrast.

The baseline is a newly matched unsplit model. The existing MD tested the released atlas v1 potential. Those trajectories retain that identity.

## Included results

`results/training_targets.npz` contains raw mean and support grids. `fit_manifest.json` records source hashes, fitting rules, QC, code and runtime versions. `training_chains.tsv` lists exact chain membership. `grid_ranges.tsv` gives model/term ranges.

The observed O-C-N grid values remain raw learned means for the prediction benchmark. Refinement deployment will record closure as a separate transformation. The closure diagnostic in the manifest has a median correction of about 0.036 degrees across grid centers; the earlier roughly 91-degree fallback defect is absent from this rebuilt grid. Some supported cells still need larger closure corrections, up to about 2.52 degrees, so per-proxy deployment checks remain necessary.

Validation checked finite grids and exact split-to-unsplit fallback below support thresholds. All twelve next-Pro surfaces and the derived closure angle were checked at grid centers and three half-grid offsets, totaling 207,360 contexts per term. These numerical tests do not establish prediction accuracy. The benchmark run is next.

## Reproduction

`rebuild.py` reuses the previous accumulator and audit logic and fits both models in one pass. To reproduce from the original audit outputs, provide `--geometry`, `--audit-summary` and a new `--out` directory. Its authoritative retained-chain manifest is resolved beside the script. Runtime versions and archive serialization can affect byte hashes; the included rescore script is frozen against the bundled fitted artifact.

The blank-only policy is conservative and excludes valid alternate conformers as well as incompatible selections. This rebuild is a corrected-cohort sensitivity analysis. Its coverage and any change in ranking must be reported with that qualification. The original frozen artifacts remain separate source records.
