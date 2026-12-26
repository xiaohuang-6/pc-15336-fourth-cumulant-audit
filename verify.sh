#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMPDIR_BUILD="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BUILD"' EXIT

SOLVER="$TMPDIR_BUILD/solve_fixed"
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$ROOT/src/solve_fixed.cpp" -o "$SOLVER"

if [[ "${1:-}" == "--tamper" ]]; then
  python3 -B "$ROOT/scripts/audit_and_prove.py" --solver "$SOLVER" --tamper
else
  python3 -B "$ROOT/scripts/audit_and_prove.py" --solver "$SOLVER"
fi
