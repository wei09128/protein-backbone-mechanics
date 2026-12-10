#!/usr/bin/env bash
set -eo pipefail
kit=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=${1:-/mnt/c/Wei/PBM}
features=${2:-$root/pbm_altloc_full_rdd_audit_v1/blank_only_geometry.csv.gz}
(cd "$kit" && sha256sum -c SHA256SUMS.txt)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d "$root/pbm_required_checks.XXXXXX")
echo "Result directory $out"
trap 'tar -czf "$out.tar.gz" -C "$(dirname "$out")" "$(basename "$out")"; echo "Return archive $out.tar.gz"' EXIT
cp -a "$kit" "$out/kit"
python "$kit/collect_pending.py" "$root" "$out/returned_status"
python "$kit/compare_old.py" "$root" "$out/old_corrected"
python "$kit/check_math.py"
python -u "$kit/ptrans_checks.py" --features "$features" \
 --headers "$kit/inputs/headers.tsv" --groups "$kit/inputs/structure_sequence_groups.tsv" \
 --original-ptrans "$kit/inputs/ORIGINAL_PTRANS_FIXED_CONTROL.json" \
 --out "$out/ptrans_checks" 2>&1 | tee "$out/PTRANS_CHECKS.log"

python "$kit/collect_pending.py" "$root" "$out/returned_status"
