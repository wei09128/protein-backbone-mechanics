#!/usr/bin/env bash
set -eo pipefail
kit=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
(cd "$kit" && sha256sum -c SHA256SUMS.txt)
root=/mnt/c/Wei/PBM
out=$(mktemp -d "$root/pbm_e1_clean.XXXXXX")
echo "Result directory $out"
trap 'tar -czf "$out.tar.gz" -C "$(dirname "$out")" "$(basename "$out")"; echo "Return archive $out.tar.gz"' EXIT
cp -a "$kit" "$out/kit"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -u "$kit/run_e1.py" \
 --atlas "$root/pbm_altloc_full_rdd_audit_v1/blank_only_geometry.csv.gz" \
 --metadata "$kit/frozen_entry_metadata.csv" --out "$out/results" 2>&1 | tee "$out/RUN.log"
