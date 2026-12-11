#!/usr/bin/env bash
set -euo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="$PWD/pbm_paper3_completion_$(date +%Y%m%d_%H%M%S)_$$"
python "$PKG/stratify.py" --csv "$PWD/chain_audit_features_pisces_consistent.csv" --pdb-dir "$PWD/pdb_cache" --output "$OUT"
