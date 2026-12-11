#!/usr/bin/env bash
set -euo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="$PWD/pbm_figure1_unified_$(date +%Y%m%d_%H%M%S)_$$"
python "$PKG/run.py" --csv "$PWD/chain_audit_features_pisces_consistent.csv" --output "$OUT"
