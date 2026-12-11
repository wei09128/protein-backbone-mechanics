#!/usr/bin/env bash
set -euo pipefail
ROOT="${PBM_ROOT:-/mnt/c/Wei/PBM}"
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
INTAKE="${1:-$ROOT/paper3_contact_switch_intake_20261006_133924_12016_RETURN.zip}"
OUT="$ROOT/paper3_contact_pairs_$(date +%Y%m%d_%H%M%S)_$$"
python "$HERE/run.py" --intake "$INTAKE" --output "$OUT" 2>&1 | tee "$OUT.log"
