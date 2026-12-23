# TICT-binder-Toolkit

**English** | [中文](README_CN.md)

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.19.775462-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.12.19.775462v1)
[![CI](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/test.yml/badge.svg)](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/test.yml)
[![CodeQL](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/codeql.yml/badge.svg)](https://github.com/YeyuSu/TICT-binder-Toolkit/actions/workflows/codeql.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)

A modular toolkit for **PAPD non-canonical amino acid (UAA) site selection**, **AlphaFold 3 structural scoring**, and **TICT_GNN active-learning binder screening**.

![TICT-binder-Toolkit overview](assets/overview.png)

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

## Requirements & Typical Runtime

| Stage | Compute | Environment | Notes |
| --- | --- | --- | --- |
| Site selection & AF3 input generation | CPU | `papd-sites` (PyMOL + RDKit) | Lightweight; scales with number of complexes and candidates |
| Structure prediction (external) | GPU (recommended) | **AlphaFold 3.0.1** (not bundled) | Run externally on generated `af3/complex` and `af3/monomer` JSONs |
| Six-metric scoring | CPU | `papd-sites` or `pip` install | Fast once `combined_analysis_results.csv` exists; CIF parsing scales with sample count |
| `TICT_GNN` training & ensemble prediction | GPU (recommended) or CPU | `tict_gnn` (PyTorch >= 2.0) | 5-fold CV; runtime depends on dataset size and device |

---

## Repository Structure

```text
TICT-binder-Toolkit/
├── assets/                # Repository overview schematic
├── tict_toolkit/          # Core PAPD-site selection, mutation, template, and scoring package
├── scripts/               # CLI entry points for the PAPD-site workflow
├── templates/             # AlphaFold 3 (template_PAPdscan.json) and Boltz2 (papd_covalent.yaml) templates
├── data/                  # Ligand documentation (LIGAND.md) and optional Boltz2 ligand pickle (PAPDL.pkl)
├── examples/
│   ├── input/             # Example binder–target complex (PDB 6M3M NTD + designed binder)
│   └── scoring/           # Real 28-site AF3 metrics tables (17_100_6m3myellow_model) and expected ranked output
├── tict_gnn/              # TICT_GNN active-learning module (PyTorch)
├── tests/                 # Unit and contract test suite
├── environment.yml        # Pinned conda environment for the PAPD-site workflow (PyMOL + RDKit)
├── environment.tict_gnn.yml  # Separate conda environment for TICT_GNN (PyTorch)
├── pyproject.toml         # PEP 621 package metadata
├── CITATION.cff           # Software citation metadata (to be completed upon preprint posting)
└── LICENSE                # MIT License
```

> Legacy v1 scripts and historical development notes have been removed from the default branch. They remain accessible in Git history at tags `v1.0.0` and `v2.0.0`.

---

## Module & Script Map

| Script / Module | Role | Status |
| --- | --- | --- |
| `scripts/reproduce.sh` | End-to-end wrapper: site selection → mutations → AF3 inputs (and optional scoring) | **Core workflow** |
| `scripts/propose_sites.py` | Called by `reproduce.sh`; selects sites and writes AF3 3.0.1 complex/monomer JSONs | **Core workflow** |
| `scripts/score_predictions.py` | Runs structural metric extraction if needed, joins complex/monomer runs, and ranks top *N* sites | **Core workflow** |
| `scripts/score_sites.py` | Ranks sites from existing complex/monomer `combined_analysis_results.csv` tables | **Core workflow** |
| `tict_gnn/scripts/*.py` | `prepare_graphs.py`, `train_5fold.py`, and `predict_ensemble.py` for active learning | **Core workflow** |
| `scripts/analyze_residues.py` | Standalone interface (`dASA`) or proximity (`Å`) residue analysis | Step-by-step utility |
| `scripts/generate_mutations.py` | Standalone glycine mutation table generator | Step-by-step utility |
| `scripts/generate_yaml.py` | Standalone Boltz2 covalent YAML generator | Optional (Boltz2) |
| `scripts/filter_binders.py` | Pre-filter binders by AF3 `ipTM` or Boltz2 binding probability | Optional / auxiliary |
| `scripts/analyze_results.py` | Summarize Boltz2 affinity outputs | Optional / auxiliary |
| `tict_toolkit/scoring/soft_gate_pareto.py`, `select_n.py` | Alternative Pareto-front site selection utilities | Optional / experimental |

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

> **Note:** AlphaFold 3.0.1 is **not** bundled in this environment. Run AF3 externally on the generated JSON inputs and pass the resulting output directories back to the scoring script.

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

> **Note:** `reproduce.sh` targets protein–protein complexes. For small-molecule or DNA targets, use `scripts/analyze_residues.py --type proximity` and `scripts/filter_binders.py`. `chains.yaml` is parsed by a lightweight flat `key: value` parser (`tict_toolkit/pipeline.py:load_chains`). Avoid YAML list brackets (`[A, B]`) or multi-line blocks.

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

You can test the scoring step immediately without running AF3 using the real 28-site AF3 metrics table for `17_100_6m3myellow_model` in [examples/scoring/](examples/scoring/README.md):

```bash
python scripts/score_sites.py \
  --complex-csv examples/scoring/complex_combined_analysis_results.csv \
  --monomer-csv examples/scoring/monomer_combined_analysis_results.csv \
  --binder-chain B \
  --n 5 \
  --output /tmp/example_sites.csv
```

Top 5 ranked sites ([examples/scoring/expected_sites.csv](examples/scoring/expected_sites.csv), `--binder-chain B --n 5`):

| `site` | `rank` | `score` | `selected` | `avg_rmsd` | `monomer_avg_rmsd` | `avg_sasa` | `monomer_avg_sasa` | `dihedral1_mean` | `monomer_dihedral1_mean_final` |
| --- | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `17_100_6m3myellow_met21:B` | 1 | `0.6837` | `True` | 2.0652 | 3.8892 | 20.8540 | 132.9620 | 17.2740 | 80.0920 |
| `17_100_6m3myellow_tyr33:B` | 2 | `0.6576` | `True` | 1.7871 | 3.4054 | 18.1880 | 208.4460 | 68.8840 | 85.8660 |
| `17_100_6m3myellow_val63:B` | 3 | `0.6445` | `True` | 0.9654 | 2.6987 | 42.9540 | 128.4080 | 52.8640 | 66.9280 |
| `17_100_6m3myellow_phe47:B` | 4 | `0.6198` | `True` | 1.0840 | 2.2057 | 29.7200 | 133.5660 | 71.4980 | 50.9340 |
| `17_100_6m3myellow_leu25:B` | 5 | `0.6091` | `True` | 2.4121 | 2.6746 | 35.1200 | 202.1840 | 40.4160 | 88.1100 |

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

The ranked table reports `site`, `rank`, `score`, `selected`, `reason`, `structure_reference`, and per-metric sigmoid columns.

- **Dihedral folding:** `dihedral1` (`C15-C7-C8-C9`) is averaged as `mean(|angle|)` across samples and folded into `[0°, 90°]` via `dihedral1_mean_final = min(dihedral1_mean, 180 - dihedral1_mean)` on both monomer and complex sides before scoring.
- **Model confidence metrics (`ipTM` / `pLDDT`):** used for upstream binder/structure pre-filtering (`scripts/filter_binders.py`), while final PAPD-site ranking uses the six PAPD-specific metrics above.

---

## Active Learning with TICT_GNN

![TICT_GNN architecture](tict_gnn/assets/tict_gnn_architecture.svg)

TICT_GNN builds sparse directed graphs (sequence neighbors `i±1, i±2` plus top-8 pair-embedding L2-norm non-local neighbors), trains a 5-fold edge-conditioned attention GNN, and outputs ensemble rankings (`score`, `prediction_std`):

```bash
cd tict_gnn
python scripts/prepare_graphs.py --config configs/my_target.yaml
python scripts/train_5fold.py --graph-pkl data/graphs/my_target_topk8.pkl --output-dir outputs/my_target --seed 42 --device cuda:0
python scripts/predict_ensemble.py --model-dir outputs/my_target --candidate-csv data/candidates.csv --embedding-dir data/embeddings --output-csv outputs/predictions.csv --embedding-format af3_monomer --filename-template '{name}_monomer_seed-1_embeddings.npz' --name-column mutation_id --device cuda:0
```

### TICT_GNN Input Format

- **Labels / candidates CSV**: configured via `name_column` (variant ID matching the filename template) and `activity_column` (training target value).
- **Embeddings (`.npz`)**: expected shapes are `single: (L, 384)` and `pair: (L, L, 128)`. Supported built-in formats:

| Format (`embedding_format`) | Single key | Pair key |
| --- | --- | --- |
| `boltz2` | `s[0]` | `z[0]` |
| `af3_monomer` | `single_embeddings` | `pair_embeddings` |
| `custom` | user-specified `single_key` | user-specified `pair_key` |

Large data files (`.npz`, `.pkl`, `.pth`) are git-ignored; place local datasets under `tict_gnn/data/`, `tict_gnn/outputs/`, and `tict_gnn/checkpoints/`. See [tict_gnn/README.md](tict_gnn/README.md) and [tict_gnn/docs/algorithm.md](tict_gnn/docs/algorithm.md) for details.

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

## Troubleshooting & FAQ

- **`PyMOL was not found on PATH`**: Activate the `papd-sites` conda environment (`conda activate papd-sites`), or pass a precomputed `candidates.csv` as the third argument to `bash scripts/reproduce.sh`.
- **`chains.yaml` fails to parse**: `load_chains` expects flat `key: value` lines (e.g., `partner_chains: A` or `partner_chains: A, D`). Do not use YAML bracket lists (`[A, D]`) or multi-line indentation.
- **Ligand chain ID changed from `C`**: If chain `C` is already used by the binder or a target chain, `PAPDGLY` is automatically reassigned to the first free letter in `A–Z` to prevent collisions; the covalent bond (`C13`–`CA`) is unchanged.
- **Why are `unpairedMsa` / `pairedMsa` empty in generated AF3 JSONs?**: The default template (`templates/template_PAPdscan.json`) leaves MSA fields blank for fast, template-consistent generation. Populate them if your AF3 workflow requires MSAs.
- **AF3 output folder layout**: Both `seed-<seed>_sample-<sample>/<name>_model.cif` (AF3 3.0.1) and legacy `seed-1_sample*/*_model.cif` are supported, with any number of samples (even 1).
- **`TICT_GNN` on CPU**: Pass `--device cpu` to `train_5fold.py` and `predict_ensemble.py` when CUDA is unavailable.

---

## License

- This repository is licensed under the [MIT License](LICENSE).
- `tict_toolkit/analysis/interfaceResidues_fixed.py` is derived from Jason Vertrees's PyMOL `interfaceResidues` script (2009), modified to suffix temporary objects with the process ID for safe parallel execution (see [tict_toolkit/third_party/README.md](tict_toolkit/third_party/README.md)).

---

## Citation

If you use this software in your research, please cite our bioRxiv preprint (see also [CITATION.cff](CITATION.cff)):

> Jiang, Y., Su, Y., Zhang, W., Xie, W., Zhang, J., Li, Y., Huang, Y., Lou, X., Zheng, S., & Liu, T. (2026). *De novo design of target-activated fluorogenic proteins with an expanded amino acid alphabet.* **bioRxiv**. https://doi.org/10.64898/2026.12.19.775462

```bibtex
@article{jiang2026fluorogenic,
  title   = {De novo design of target-activated fluorogenic proteins with an expanded amino acid alphabet},
  author  = {Jiang, Yihaofan and Su, Yeyu and Zhang, Wei and Xie, Wei and Zhang, Jiayi and Li, Yuxuan and Huang, Yanjie and Lou, Xiaoding and Zheng, Shuangjia and Liu, Tao},
  journal = {bioRxiv},
  year    = {2026},
  month   = dec,
  doi     = {10.64898/2026.12.19.775462},
  url     = {https://www.biorxiv.org/content/10.64898/2026.12.19.775462v1}
}
```
