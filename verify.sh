#!/usr/bin/env bash
set -euo pipefail
if [ "${PYTHONOPTIMIZE:-}" != "" ] && [ "${PYTHONOPTIMIZE:-}" != "0" ]; then
    echo "ERROR: PYTHONOPTIMIZE must not be set." >&2
    exit 2
fi
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
python3 -B scripts/check_all.py
