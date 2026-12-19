# TICT_GNN Notice and Attribution

The `tict_gnn/` active-learning module was originally developed by **Wei Xie** ([@twothsnd](https://github.com/twothsnd)) and integrated into `TICT-binder-Toolkit` with the author's explicit permission, renamed to **TICT_GNN**:

- **Author:** Wei Xie ([@twothsnd](https://github.com/twothsnd))
- **Upstream repository:** https://github.com/twothsnd/BindGraph
- **Fork reference:** https://github.com/YeyuSu/BindGraph (commit `bb5a774`)

It is distributed as part of `TICT-binder-Toolkit` under the [MIT License](../LICENSE).

Changes made during integration:
- Placed under the `tict_gnn/` subdirectory as an independently installable module (`tict_gnn`), keeping PyTorch/CUDA dependencies separate from the CPU-only PAPD-site workflow.
- Renamed package, module, configs, docs, and environment files to `TICT_GNN` / `tict_gnn`.
- Added the architecture schematic (`assets/tict_gnn_architecture.svg`) and removed internal repository setup notes (`docs/github_setup.md`).
- Updated `tict_gnn/README.md` with integration context and cross-links to the root repository.
