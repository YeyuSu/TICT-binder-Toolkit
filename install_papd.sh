#!/usr/bin/env bash
# Create the pinned conda environment for the PAPD-site workflow.
# PyMOL and RDKit are installed from conda-forge.
set -euo pipefail
cd "$(dirname "$0")"
if ! command -v conda >/dev/null 2>&1; then
  echo "conda is required. See environment.yml for the environment specification." >&2
  exit 1
fi
conda env create -f environment.yml
echo "Next step: conda activate papd-sites"
