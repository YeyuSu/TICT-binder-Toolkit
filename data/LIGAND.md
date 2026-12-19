# PAPD Ligand

The paper uses **AlphaFold 3.0.1** for structure prediction. Each site job is generated from `templates/template_PAPdscan.json`.

- The ligand is defined inline in the JSON `userCCD` block with CCD name `PAPDGLY`.
- The covalent bond connects ligand atom `C13` to the mutated glycine `CA` on the binder chain using its **1-based sequence index** (not the author residue number).
- The ligand chain ID defaults to `C`. If the binder or any partner chain already uses `C`, the first unused letter in `A–Z` is assigned to prevent duplicate chain IDs.
- The scoring runner (`tict_toolkit/scoring/unified_analysis_runner.py`) searches predicted CIF files for the residue name `PAPDGLY`.

## Dihedral Angles

The dihedral angle used for scoring is `C15-C7-C8-C9`, folded as `dihedral1_mean_final`. The analysis runner also reports `dihedral_donor` and `dihedral3`, which are not included in the six-metric weighted sigmoid score.

## Boltz2 Compatibility Files

`data/PAPDL.pkl` and `templates/papd_covalent.yaml` are retained for optional **Boltz2** workflows. The AlphaFold 3 PAPD-scan pipeline does **not** load `data/PAPDL.pkl`.
