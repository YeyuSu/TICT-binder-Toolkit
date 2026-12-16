#!/usr/bin/env bash
# Propose Gly mutations and covalent PAPDL YAML from a candidate table.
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
  echo "usage: bash scripts/reproduce.sh examples/input/example_model_0.cif examples/input/chains.yaml [candidates.csv]" >&2
  exit 2
fi

CIF="$1"
CHAINS="$2"
CANDIDATES="${3:-${ROOT}/examples/input/candidates.csv}"
OUT="${PAPD_OUT:-${ROOT}/results/reproduce}"
TEMPLATE="${ROOT}/templates/papd_covalent.yaml"

mkdir -p "$OUT"
RENDERED="${OUT}/papd_covalent.yaml"

"$PY" - "$CHAINS" "$TEMPLATE" "$RENDERED" << 'PY'
import sys
from pathlib import Path
sys.path.insert(0, ".")
from tict_toolkit.pipeline import load_chains, render_covalent_template
chains = load_chains(Path(sys.argv[1]))
Path(sys.argv[3]).write_text(
    render_covalent_template(Path(sys.argv[2]), chains["binder_chain"]),
    encoding="utf-8",
)
Path(sys.argv[3]).with_suffix(".chains").write_text(
    chains["binder_chain"] + "\n" + chains["structure_id"] + "\n",
    encoding="utf-8",
)
print(chains["binder_chain"])
PY

BINDER="$(head -n 1 "${OUT}/papd_covalent.chains")"

if [[ ! -f "$CANDIDATES" ]]; then
  echo "没有候选表 ${CANDIDATES}。" >&2
  echo "界面分析还需要 PyMOL 和 tict_toolkit/analysis/interfaceResidues_fixed.py。" >&2
  exit 1
fi

"$PY" scripts/generate_mutations.py \
  --input-csv "$CANDIDATES" \
  --cif-dir "$(dirname "$CIF")" \
  --output "${OUT}/mutations.csv" \
  --workers 1

"$PY" scripts/generate_yaml.py \
  --input-csv "${OUT}/mutations.csv" \
  --template "$RENDERED" \
  --output-dir "${OUT}/yaml" \
  --target-chain "$BINDER" \
  --residue-chain "$BINDER" \
  --overwrite

"$PY" - "$BINDER" "${ROOT}/templates/template_PAPdscan.json" "${OUT}/mutations.csv" "${OUT}/af3" << 'PY'
import csv
import sys
from pathlib import Path
sys.path.insert(0, ".")
from tict_toolkit.pipeline import render_af3_job
binder, template, mutations, out_dir = sys.argv[1:]
out = Path(out_dir)
out.mkdir(parents=True, exist_ok=True)
with open(mutations, encoding="utf-8") as handle:
    for row in csv.DictReader(handle):
        text = render_af3_job(
            Path(template),
            row["mutated_sequence"],
            int(row["residue_number"]),
            row["mutation_id"],
            binder,
        )
        (out / f"{row['mutation_id']}.json").write_text(text, encoding="utf-8")
print(out.resolve())
PY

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
  echo "候选突变已写出。挑选需要 AF3 复合物和单体的 combined_analysis_results.csv。"
  echo "设置 PAPD_AF3_COMPLEX_CSV 和 PAPD_AF3_MONOMER_CSV 后再运行。"
  echo "${OUT}/mutations.csv"
fi
