# TICT-binder-Toolkit

**English** | [中文](README_CN.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)

A modular toolkit for **PAPD non-canonical amino acid (UAA) site selection**, **AlphaFold 3 structural scoring**, and **TICT_GNN active-learning binder screening**.

---

## Overview

Given a binder–target complex, this repository provides two complementary workflows:

1. **PAPD-site selection & AlphaFold 3 scoring (`tict_toolkit/`, `scripts/`)**
   - Identify candidate incorporation sites on the binder chain using either protein–protein interface burial (`dASA > 1.0`) or spatial proximity (`5 Å` cutoff to target/ligand chains).
   - Mutate each candidate site to glycine and generate paired AlphaFold 3.0.1 job inputs (`complex` and `monomer`) containing the covalent `PAPDGLY` ligand (`C13` bonded to `CA`).
   - Score and rank predicted structures using the equal-weight mean of six sigmoid-transformed structural metrics comparing monomer vs. complex states.
2. **Active-learning binder screening (`tict_gnn/`)**
   - Train a 5-fold edge-conditioned attention GNN (`TICT_GNN`) on sparse top-*k* graphs built from Boltz2 or AlphaFold 3 single and pair embeddings.
   - Rank candidate variants with the 5-fold ensemble mean and prediction standard deviation.
   - See [tict_gnn/README.md](tict_gnn/README.md) and [tict_gnn/docs/algorithm.md](tict_gnn/docs/algorithm.md) for full details.

---

## Repository Structure

```text
TICT-binder-Toolkit/
├── tict_toolkit/          # Core PAPD-site selection, mutation, template, and scoring package
├── scripts/               # CLI entry points for the PAPD-site workflow
├── templates/             # AlphaFold 3 (template_PAPdscan.json) and Boltz2 (papd_covalent.yaml) templates
├── data/                  # Ligand documentation (LIGAND.md) and optional Boltz2 ligand pickle (PAPDL.pkl)
├── examples/
│   ├── input/             # Example binder–target complex (PDB 6M3M NTD + designed binder)
│   └── scoring/           # Minimal synthetic AF3 metrics tables and expected ranked output
├── tict_gnn/             # Integrated TICT_GNN active-learning module (MIT; active-learning module; see tict_gnn/NOTICE.md)
├── tests/                 # Unit and contract test suite
├── environment.yml        # Pinned conda environment for the PAPD-site workflow (PyMOL + RDKit)
├── environment.tict_gnn.yml  # Separate conda environment for TICT_GNN (PyTorch)
├── pyproject.toml         # PEP 621 package metadata
├── CITATION.cff           # Software citation metadata (to be completed upon preprint posting)
└── LICENSE                # MIT License
```

> Legacy v1 scripts and historical development notes have been removed from the default branch. They remain accessible in Git history at tags `v1.0.0` and `v2.0.0`.

---

## Installation

### 1. PAPD-site Workflow (CPU + PyMOL)

The pinned conda environment installs Python 3.11, NumPy, Pandas, Biopython, SciPy, PyMOL, and RDKit:

```bash
bash install_papd.sh
conda activate papd-sites
pip install -e .
```

If you only need the Python scoring/parsing utilities (without PyMOL-based geometric site selection):

```bash
pip install -r requirements.txt
pip install -e .
```

> **Note:** AlphaFold 3.0.1 is **not** bundled in this environment. You run AF3 externally on the generated JSON inputs and pass the resulting output directories back to the scoring script.

### 2. TICT_GNN Active-Learning Module (Optional, PyTorch / GPU)

To keep PyTorch/CUDA dependencies separate from the CPU-only PAPD-site workflow, install `tict_gnn/` in its own environment:

```bash
conda env create -f environment.tict_gnn.yml
conda activate tict_gnn
pip install -e tict_gnn/
```

For GPU training, install the PyTorch build matching your CUDA runtime. See [tict_gnn/README.md](tict_gnn/README.md) for usage instructions.

---

## Quick Start: PAPD-site Workflow

### One-command pipeline

Prepare your complex CIF and a flat `key: value` chain-role file (see [examples/input/chains.yaml](examples/input/chains.yaml)):

- `structure_id`: structure identifier (matches the CIF filename stem).
- `binder_chain`: single-letter chain ID where PAPD will be introduced.
- `partner_chains`: target chain ID(s), space- or comma-separated.
- `mode`: `protein`.
- `site_rule`: `interface` (protein interface `dASA`) or `proximity` (distance cutoff in Å).
- `cutoff`: threshold value (`1.0` for `interface`, `5.0` for `proximity`).

> **Note:** `chains.yaml` is parsed by a lightweight flat `key: value` parser (see `tict_toolkit/pipeline.py:load_chains`). Avoid YAML list brackets (`[A, B]`) or multi-line blocks.

Run on the bundled example complex (chain `B` = binder, chain `A` = SARS-CoV-2 N-protein NTD, PDB `6M3M`):

```bash
bash scripts/reproduce.sh examples/input/17_100_6m3myellow_model.cif examples/input/chains.yaml
```

This writes:
- `results/reproduce/candidates.csv` — selected candidate sites
- `results/reproduce/mutations.csv` — glycine-mutated sequences
- `results/reproduce/papd_covalent.yaml` — rendered Boltz2 covalent template
- `results/reproduce/af3/monomer/` — AlphaFold 3.0.1 monomer inputs (binder + `PAPDGLY`)
- `results/reproduce/af3/complex/` — AlphaFold 3.0.1 complex inputs (target chains + binder + `PAPDGLY`)

The `PAPDGLY` ligand is assigned chain `C` by default, or the first unused letter `A–Z` if `C` is occupied. The covalent bond always connects ligand atom `C13` to glycine `CA` using the 1-based sequence index. See [data/LIGAND.md](data/LIGAND.md) for ligand details.

### Scoring AlphaFold 3.0.1 outputs

After running AlphaFold 3.0.1, each site directory should contain `seed-<seed>_sample-<sample>/<name>_model.cif` (or legacy `seed-1_sample*/*_model.cif`; any number of samples is supported). Score complex and monomer outputs in one command:

```bash
python scripts/score_predictions.py \
  --complex-dir af3_complex_out \
  --monomer-dir af3_monomer_out \
  --n 20 \
  --output sites.csv
```

If `combined_analysis_results.csv` is not yet present in either directory, `score_predictions.py` automatically invokes `tict_toolkit.scoring.unified_analysis_runner` first.

You can test the scoring step immediately without running AF3 using the synthetic fixture in [examples/scoring/](examples/scoring/README.md):

```bash
python scripts/score_sites.py \
  --complex-csv examples/scoring/complex_combined_analysis_results.csv \
  --monomer-csv examples/scoring/monomer_combined_analysis_results.csv \
  --n 2 \
  --output /tmp/example_sites.csv
```

### Step-by-step commands

```bash
python scripts/analyze_residues.py --type interface --input-dir structures --chains B --output candidates.csv
python scripts/analyze_residues.py --type proximity --input-dir structures --query-chain B --target-chain A --cutoff 5 --output candidates.csv
python scripts/generate_mutations.py --input-csv candidates.csv --cif-dir structures --output mutations.csv
python scripts/generate_yaml.py --input-csv mutations.csv --template results/reproduce/papd_covalent.yaml --target-chain B --residue-chain B --output-dir yaml
python scripts/score_sites.py --complex-csv complex/combined_analysis_results.csv --monomer-csv monomer/combined_analysis_results.csv --n 20 --output sites.csv
```

---

## Scoring Method

Sites are ranked by the equal-weight mean (weight `1/6` each) of six sigmoid-transformed metrics (`tict_toolkit/scoring/weighted_sigmoid.py`):

$$s_i = \sigma\!\left(\text{direction}_i \cdot \frac{x_i / T_i - 1}{0.2}\right), \qquad \text{score} = \frac{1}{6}\sum_{i=1}^{6} s_i$$

| Metric column | State | Direction | Threshold $T$ | Weight |
| --- | --- | --- | --- | --- |
| `monomer_avg_rmsd` | Monomer RMSD | Higher is better (+1) | 2 | 1/6 |
| `avg_rmsd` | Complex RMSD | Lower is better (-1) | 1 | 1/6 |
| `monomer_avg_sasa` | Monomer SASA | Higher is better (+1) | 100 | 1/6 |
| `avg_sasa` | Complex SASA | Lower is better (-1) | 50 | 1/6 |
| `monomer_dihedral1_mean_final` | Monomer dihedral | Higher is better (+1) | 30 | 1/6 |
| `dihedral1_mean` | Complex `dihedral1_mean_final` | Lower is better (-1) | 15 | 1/6 |

The ranked table reports `site`, `score`, `rank`, `selected`, `reason`, and `structure_reference`.

> The `tict_toolkit/scoring/` directory also retains `soft_gate_pareto.py` and `select_n.py` as alternative/experimental Pareto selection utilities; the paper's default ranking uses `weighted_sigmoid.py`.

---

## Active Learning with TICT_GNN

![TICT_GNN architecture](tict_gnn/assets/tict_gnn_architecture.svg)

TICT_GNN takes single and pair embeddings (`.npz`) from Boltz2 or AlphaFold 3 monomer predictions, builds sparse directed graphs (sequence neighbors `i±1, i±2` plus top-8 pair-embedding L2-norm non-local neighbors), trains a 5-fold edge-conditioned attention GNN, and outputs ensemble rankings (`score`, `prediction_std`):

```bash
cd tict_gnn
python scripts/prepare_graphs.py --config configs/my_target.yaml
python scripts/train_5fold.py --graph-pkl data/graphs/my_target_topk8.pkl --output-dir outputs/my_target --seed 42 --device cuda:0
python scripts/predict_ensemble.py --model-dir outputs/my_target --candidate-csv data/candidates.csv --embedding-dir data/embeddings --output-csv outputs/predictions.csv --embedding-format af3_monomer --filename-template '{name}_monomer_seed-1_embeddings.npz' --name-column mutation_id --device cuda:0
```

See [tict_gnn/README.md](tict_gnn/README.md) and [tict_gnn/NOTICE.md](tict_gnn/NOTICE.md) for details and upstream attribution.

---

## Testing

```bash
pytest tests/ -v -m "not requires_pymol"
```

Or with standard `unittest` (requires `numpy`, `pandas`, `scipy`, `biopython`, `tqdm`):

```bash
python -m unittest discover -s tests -p "test_*.py" -v
```

---

## Contributors

- **Yeyu Su** ([@YeyuSu](https://github.com/YeyuSu)) — PAPD-site selection workflow, AlphaFold 3 scoring pipeline, and repository maintenance.
- **Wei Xie** ([@twothsnd](https://github.com/twothsnd)) — Author of the `TICT_GNN` active-learning module (originally developed at [twothsnd/BindGraph](https://github.com/twothsnd/BindGraph)).

---

## Third-Party Attributions & License

- This repository is licensed under the [MIT License](LICENSE).
- `tict_gnn/` is contributed by Wei Xie ([@twothsnd](https://github.com/twothsnd)), adapted from the [upstream repository](https://github.com/twothsnd/BindGraph) with the author's permission (see [tict_gnn/NOTICE.md](tict_gnn/NOTICE.md)).
- `tict_toolkit/analysis/interfaceResidues_fixed.py` is derived from Jason Vertrees's PyMOL `interfaceResidues` script (2009), modified to suffix temporary objects with the process ID for safe parallel execution (see [tict_toolkit/third_party/README.md](tict_toolkit/third_party/README.md)).

---

## Citation

The preprint is being prepared. Title, authors, and DOI will be populated in [CITATION.cff](CITATION.cff) upon release.

```yaml
title: ""
authors: ""
doi: ""
```
