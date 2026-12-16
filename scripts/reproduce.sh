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
  echo "没有候选表时，会用 PyMOL 按 chains.yaml 选点。" >&2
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
  echo "下一步：用 AlphaFold 3.0.1 预测 ${OUT}/af3/complex 和 ${OUT}/af3/monomer。"
  echo "每个位点至少 5 个 seed-1_sample*，每个样本一个 *_model.cif。"
  echo "预测完成后："
  echo "  PAPD_AF3_COMPLEX_CSV=<复合物>/combined_analysis_results.csv \\"
  echo "  PAPD_AF3_MONOMER_CSV=<单体>/combined_analysis_results.csv \\"
  echo "  PAPD_N=20 bash scripts/reproduce.sh \"$CIF\" \"$CHAINS\" ${3:-}"
fi
