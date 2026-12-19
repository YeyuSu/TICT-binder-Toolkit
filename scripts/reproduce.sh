#!/usr/bin/env bash
# User complex in, AlphaFold 3 PAPD inputs out.
# Scoring runs only when both AF3 result tables are provided.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
if command -v python >/dev/null 2>&1; then
  PY=python
else
  PY=python3
fi

if [[ $# -lt 2 ]]; then
  echo "usage: bash scripts/reproduce.sh complex.cif chains.yaml [candidates.csv]" >&2
  echo "If candidates.csv is omitted, sites are selected with PyMOL using chains.yaml." >&2
  exit 2
fi

CIF="$1"
CHAINS="$2"
OUT="${PAPD_OUT:-${ROOT}/results/reproduce}"
EXTRA=()
if [[ $# -ge 3 ]]; then
  EXTRA=(--candidates "$3")
fi

"$PY" scripts/propose_sites.py "$CIF" "$CHAINS" --output-dir "$OUT" "${EXTRA[@]}"

BINDER="$("$PY" - "$CHAINS" << 'PY'
import sys
from pathlib import Path
sys.path.insert(0, ".")
from tict_toolkit.pipeline import load_chains
print(load_chains(Path(sys.argv[1]))["binder_chain"].upper())
PY
)"

if [[ -n "${PAPD_AF3_COMPLEX_CSV:-}" && -n "${PAPD_AF3_MONOMER_CSV:-}" ]]; then
  "$PY" scripts/score_sites.py \
    --complex-csv "$PAPD_AF3_COMPLEX_CSV" \
    --monomer-csv "$PAPD_AF3_MONOMER_CSV" \
    --complex-dir "${PAPD_AF3_COMPLEX:-}" \
    --monomer-dir "${PAPD_AF3_MONOMER:-}" \
    --binder-chain "$BINDER" \
    --n "${PAPD_N:-20}" \
    --output "${OUT}/sites.csv"
else
  echo "Next: run AlphaFold 3.0.1 on ${OUT}/af3/complex and ${OUT}/af3/monomer."
  echo "Each site directory should contain seed-<seed>_sample-<sample>/<name>_model.cif."
  echo "After prediction, score the sites with:"
  echo "  $PY scripts/score_predictions.py --complex-dir <complex_out> --monomer-dir <monomer_out> --n 20 --output sites.csv"
fi
