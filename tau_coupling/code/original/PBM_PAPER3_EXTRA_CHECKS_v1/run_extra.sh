#!/usr/bin/env bash
set -euo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CSV="$PWD/chain_audit_features_pisces_consistent.csv"
OUT="$PWD/pbm_paper3_extra_$(date +%Y%m%d_%H%M%S)_$$"
mkdir "$OUT"
python "$PKG/windows.py" --csv "$CSV" --output "$OUT/windows"
python "$PKG/audit_groups.py" --csv "$CSV" --output "$OUT/group_audit"
python "$PKG/ala_fit.py" --csv "$CSV" --partition "$PKG/evidence/partition.csv" --output "$OUT/ala" --execute
if [[ -f "$OUT/group_audit/groups.csv" ]]; then
 python "$PKG/group_fit.py" --csv "$CSV" --groups "$OUT/group_audit/groups.csv" --output "$OUT/homology" --execute
fi
python - "$OUT" <<'PY'
import sys,zipfile
from pathlib import Path
p=Path(sys.argv[1])
with zipfile.ZipFile(p/'RETURN_TO_CHAT.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in p.rglob('*'):
  if f.is_file() and f.suffix in ['.json','.csv']:z.write(f,str(f.relative_to(p)))
print('UPLOAD',p/'RETURN_TO_CHAT.zip')
PY
