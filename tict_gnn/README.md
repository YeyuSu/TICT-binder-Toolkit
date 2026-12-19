

# TICT_GNN

![TICT_GNN architecture](assets/tict_gnn_architecture.svg)

TICT_GNN is a sparse pair-embedding graph neural network for protein binder
screening. It is designed as the model-training and candidate-ranking module in
an AI-guided binder engineering workflow.

TICT_GNN can use structure-derived single and pair representations from
different backbone or complex-structure models. In the current examples:

- CHD: Boltz2 single embeddings as node features and Boltz2 pair embeddings as
  edge features.
- NTD: AF3 monomer single embeddings as node features and AF3 monomer
  pair embeddings as edge features.

The graph construction, GNN architecture, cross-validation training loop, and
ensemble prediction logic are shared across targets.

## Algorithm

1. Load one `.npz` embedding file per sequence or candidate.
2. Use the single embedding as node features.
3. Use the pair embedding as edge features.
4. Build a sparse directed graph:
   - sequence-local edges: `i-2`, `i-1`, `i+1`, `i+2`
   - non-local edges: top-8 pair-embedding L2-norm neighbors per node
5. Train an edge-conditioned attention GNN with attention pooling.
6. Select each fold checkpoint by validation Spearman rho.
7. Predict candidates with the mean of 5 fold models.

See [docs/algorithm.md](docs/algorithm.md) for a fuller description.

## Repository layout

```text
TICT_GNN/
  configs/                  Example CHD and NTD configs
  docs/                     Algorithm notes
  scripts/                  CLI entry points
  src/tict_gnn/            Core package
```

Large data files are intentionally excluded from the repository:

- `.npz` embedding files
- graph `.pkl` files
- trained `.pth` checkpoints
- full prediction CSVs

Put those under `data/`, `outputs/`, or `checkpoints/`; they are ignored by
`.gitignore`.

## Install

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e .
```

For GPU training, install a PyTorch build that matches your CUDA runtime before
or after the editable install.

## Prepare graph data

Edit a config file first:

```bash
cp configs/chd_boltz2.yaml configs/my_chd.yaml
```

Then set:

- `input_csv`
- `embedding_dir`
- `output_pkl`
- CSV column names
- embedding file template

Run:

```bash
python scripts/prepare_graphs.py --config configs/my_chd.yaml
```

For NTD:

```bash
cp configs/ntd_af3_monomer.yaml configs/my_ntd.yaml
python scripts/prepare_graphs.py --config configs/my_ntd.yaml
```

## Train 5-fold models

```bash
python scripts/train_5fold.py \
  --graph-pkl data/graphs/chd_boltz2_topk8.pkl \
  --output-dir outputs/chd_boltz2 \
  --seed 42 \
  --device cuda:0
```

The output directory will contain:

- `fold1_best.pth` to `fold5_best.pth`
- `fold_results.csv`
- `training.log`

## Predict candidates

```bash
python scripts/predict_ensemble.py \
  --model-dir outputs/chd_boltz2 \
  --candidate-csv data/candidates.csv \
  --embedding-dir data/boltz2_embeddings \
  --output-csv outputs/chd_boltz2_all_predictions.csv \
  --embedding-format boltz2 \
  --filename-template 'embeddings_{name}.npz' \
  --name-column mutation_id \
  --device cuda:0
```

For AF3 monomer embeddings:

```bash
python scripts/predict_ensemble.py \
  --model-dir outputs/ntd_af3_monomer \
  --candidate-csv data/ntd_candidates.csv \
  --embedding-dir data/af3_monomer_embeddings \
  --output-csv outputs/ntd_af3_monomer_all_predictions.csv \
  --embedding-format af3_monomer \
  --filename-template '{name}_monomer_seed-1_embeddings.npz' \
  --name-column mutation_id \
  --lowercase-name \
  --device cuda:0
```

## Provenance and License

TICT_GNN was originally developed by **Wei Xie** ([@twothsnd](https://github.com/twothsnd)) at [twothsnd/BindGraph](https://github.com/twothsnd/BindGraph) and merged into `TICT-binder-Toolkit` with the author's permission as the active-learning module. It is distributed under the repository's [MIT License](../LICENSE). See [NOTICE.md](NOTICE.md) for attribution details.

For the main PAPD-site design and AlphaFold 3 scoring toolkit, see the [root README](../README.md).
