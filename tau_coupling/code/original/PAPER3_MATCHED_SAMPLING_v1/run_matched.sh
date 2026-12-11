#!/usr/bin/env bash
set -euo pipefail
TASK_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
TASK_OUTPUT="${1:-/mnt/c/Wei/PBM/paper3_matched_sampling_v1_out}"
python -u "$TASK_DIR/run.py" \
 --csv /mnt/c/Wei/PBM/chain_audit_features_pisces_consistent.csv \
 --model /mnt/c/Wei/PBM/paper3_tau_precision_v1_out/TAU_PRECISION_RETURN.zip \
 --output "$TASK_OUTPUT" 2>&1 | tee "${TASK_OUTPUT}_console.log"
