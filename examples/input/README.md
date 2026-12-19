# Example Complex Input

`17_100_6m3myellow_model.cif` is a binder–target complex used in the paper, including full atomic coordinates:

- **Chain A (target):** SARS-CoV-2 nucleocapsid protein N-terminal domain (NTD, PDB `6M3M`), 138 residues.
- **Chain B (binder):** Designed protein binder, 100 residues.

Chain roles are specified in `chains.yaml`: `binder_chain: B`, `partner_chains: A`, `site_rule: interface`, `cutoff: 1.0`. The structure ID is taken from the CIF filename stem (`17_100_6m3myellow_model`).

Run geometric site selection and AlphaFold 3.0.1 input generation (requires PyMOL on `PATH`):

```bash
bash scripts/reproduce.sh examples/input/17_100_6m3myellow_model.cif examples/input/chains.yaml
```

To use your own complex, replace both arguments with your CIF file and a matching `chains.yaml`.
