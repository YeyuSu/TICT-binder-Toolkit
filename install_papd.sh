#!/usr/bin/env bash
# Create the pinned environment. PyMOL and RDKit come from conda-forge.
set -euo pipefail
cd "$(dirname "$0")"
if ! command -v conda >/dev/null 2>&1; then
  echo "需要 conda。环境定义在 environment.yml。" >&2
  exit 1
fi
conda env create -f environment.yml
echo "下一步: conda activate papd-sites"
