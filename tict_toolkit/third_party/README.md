# interfaceResidues_fixed

The interface-residue script is located at `tict_toolkit/analysis/interfaceResidues_fixed.py`.

It is imported by the PyMOL subprocess from `tict_toolkit/analysis/` and called as:

```python
interfaceResidues(complex, "c. <binder_chain>", "c. <partner_chain>", cutoff=1.0, selName=...)
```

Per-residue `dASA` values are written to the selection's B-factor field (default cutoff: `1.0`).

**Attribution:** Originally authored by Jason Vertrees (2009, PyMOL Wiki). The copy bundled here appends the process ID to temporary PyMOL object/selection names to prevent collisions during parallel execution.

The 5 Å proximity analysis (`proximity_residues.py`) does not depend on this file.
