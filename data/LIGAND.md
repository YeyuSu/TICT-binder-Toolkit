# PAPD Ligand

The paper uses **AlphaFold 3.0.1** for structure prediction. Each site job is generated from `templates/template_PAPdscan.json`.

- The ligand is defined inline in the JSON `userCCD` block with CCD name `PAPDGLY` (`C15H13N3`, 31 atoms).
- Note on CCD header metadata: `_chem_comp.formula_weight` in `template_PAPdscan.json` is recorded as `235.11` (monoisotopic exact mass `235.1106`; standard IUPAC average molecular weight is `235.29`). All `pdbx_leaving_atom_flag` entries are `N` because the covalent bond is specified explicitly via `bondedAtomPairs`.
- The covalent bond connects ligand atom `C13` to the mutated glycine `CA` on the binder chain using its **1-based sequence index** (not the author residue number).
- The ligand chain ID defaults to `C`. If the binder or any partner chain already uses `C`, the first unused letter in `A–Z` is assigned to prevent duplicate chain IDs.
- The scoring runner (`tict_toolkit/scoring/unified_analysis_runner.py`) searches predicted CIF files for the residue name `PAPDGLY`.

## Dihedral Angles

The dihedral angle used for scoring is `C15-C7-C8-C9`, averaged as `mean(|angle|)` across samples (`dihedral1_mean`) and folded into `[0°, 90°]` via:

```text
dihedral1_mean_final = min(dihedral1_mean, 180 - dihedral1_mean)
```

The analysis runner also reports `dihedral_donor` (`C17-C5-C6-C7`) and `dihedral3` (plane `(C9,C8,N14)` vs. plane `(C4,C5,C17)`), which are not included in the six-metric weighted sigmoid score.

## Boltz2 Compatibility Files

`data/PAPDL.pkl` and `templates/papd_covalent.yaml` are retained for optional **Boltz2** workflows. The AlphaFold 3 PAPD-scan pipeline does **not** load `data/PAPDL.pkl`.

- `data/PAPDL.pkl` is a serialized `rdkit.Chem.rdchem.Mol` object (3,379 bytes).
- SHA-256: `e3a8fbe937d858abe7452cf6efa0b2736501667bb52a418166eadf668a03ba57`
