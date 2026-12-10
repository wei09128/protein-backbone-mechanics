# PBM held-out three-term scorer

The scorer checks all frozen input hashes and joins geometry, B30 metadata and strata by stable keys. It uses matched unsplit and v2 periodic Catmull–Rom interpolation at cell centers and interpolates the stock CDL v1.2 target grid at its native nodes, as in the historical interpolated comparator. O–C–N uses mOCN. The stock C–N predictor uses the next residue and its following-Pro class. MechLib uses the outgoing anchor.

The main endpoint is B30 Cα–C–N(next). It averages junction errors within structures and structures within sequence components. Components carry equal weight. For cross-program contrasts, shared components receive the same bootstrap weight in both strata. It reports full-QC and before-Pro subsets, secondary terms, and common coverage. Fallback coverage flags any undersupported node in the 16-node interpolation stencil, including nodes whose interpolation weight may be zero.

The historical ten-term panel and archived v1 comparison are separate follow-ups. This package uses the matched unsplit comparator for all three terms.

Run from /mnt/c/Wei/PBM. Save this package and retain the original installed CDL database.

```bash
kit=PBM_V2_HELDOUT_SCORE
(cd "$kit" && sha256sum -c SHA256SUMS.txt) &&
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python "$kit/score.py" \
  --junctions pbm_v2_geometry_qc_v1/junctions.tsv \
  --metadata pbm_v2_geometry_metadata_v1/junction_metadata.tsv \
  --strata "$kit/refinement_strata.tsv" \
  --targets pbm_v2_training_fit_v1/training_targets.npz \
  --fit-manifest pbm_v2_training_fit_v1/fit_manifest.json \
  --cdl "$HOME/phenix-2.2.1-6174/lib/python3.11/site-packages/mmtbx/conformation_dependent_library/cdl_database.py" \
  --addendum "$kit/PBM_V2_SCORING_ADDENDUM_20261106.md" \
  --check-only
```

Once the check passes and the implementation review is complete, replace --check-only with --out pbm_v2_heldout_score_v1. Return score_summary.json and structure_mae.tsv. The output folder must be new.
