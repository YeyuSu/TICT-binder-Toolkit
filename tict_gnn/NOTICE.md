# TICT_GNN Notice and Attribution

The `tict_gnn/` active-learning module is adapted with the explicit permission of the upstream author and renamed to **TICT_GNN** inside this repository:

- **Upstream repository:** https://github.com/twothsnd/BindGraph
- **Fork reference:** https://github.com/YeyuSu/BindGraph (commit `bb5a774`)

It is distributed as part of `TICT-binder-Toolkit` under the [MIT License](../LICENSE).

Changes made during integration:
- Placed under the `tict_gnn/` subdirectory as an independently installable module (`tict_gnn`), keeping PyTorch/CUDA dependencies separate from the CPU-only PAPD-site workflow.
- Renamed package, module, configs, docs, and environment files to `TICT_GNN` / `tict_gnn`.
- Removed the branded social preview image and internal repository setup notes (`docs/github_setup.md`).
- Updated `tict_gnn/README.md` with integration context and cross-links to the root repository.
