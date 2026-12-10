#!/usr/bin/env bash
set -eo pipefail
kit=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd /mnt/c/Wei/PBM
(cd "$kit" && sha256sum -c SHA256SUMS.txt)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python "$kit/score.py" \
  --junctions pbm_v2_geometry_qc_v1/junctions.tsv \
  --metadata pbm_v2_geometry_metadata_v1/junction_metadata.tsv \
  --strata PBM_V2_HELDOUT_SCORE/refinement_strata.tsv \
  --targets "$kit/results/training_targets.npz" \
  --fit-manifest "$kit/results/fit_manifest.json" \
  --cdl "$HOME/phenix-2.2.1-6174/lib/python3.11/site-packages/mmtbx/conformation_dependent_library/cdl_database.py" \
  --addendum PBM_V2_HELDOUT_SCORE/PBM_V2_SCORING_ADDENDUM_20261106.md \
  --out pbm_clean_benchmark_results_v1
tar -czf PBM_CLEAN_BENCHMARK_RESULTS_v1.tar.gz pbm_clean_benchmark_results_v1
printf 'Return PBM_CLEAN_BENCHMARK_RESULTS_v1.tar.gz\n'
