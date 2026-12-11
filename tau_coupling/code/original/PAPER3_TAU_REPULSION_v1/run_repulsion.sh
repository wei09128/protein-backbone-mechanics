#!/usr/bin/env bash
set -euo pipefail
TASK_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
TASK_INPUT="${1:-/mnt/c/Wei/PBM/paper3_tau_precision_v1_out/TAU_PRECISION_RETURN.zip}"
TASK_OUTPUT="${2:-/mnt/c/Wei/PBM/paper3_tau_repulsion_v1_out}"
python -u "$TASK_DIR/run.py" --input "$TASK_INPUT" --output "$TASK_OUTPUT" 2>&1 | tee "${TASK_OUTPUT}_console.log"
