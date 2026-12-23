# Scoring Example (`17_100_6m3myellow_model`)

This directory contains **real AlphaFold 3.0.1 summary metrics** for 28 candidate incorporation sites on the example binder–target complex [examples/input/17_100_6m3myellow_model.cif](../input/17_100_6m3myellow_model.cif), matching the column schema written by `tict_toolkit/scoring/unified_analysis_runner.py`.

- `complex_combined_analysis_results.csv` — complex-state AF3 metrics for 28 sites (`17_100_6m3myellow_<res><num>`).
- `monomer_combined_analysis_results.csv` — corresponding monomer-state AF3 metrics (trailing `_monomer` suffix stripped from `folder_name` so IDs join cleanly with the complex table).
- `expected_sites.csv` — reference ranked output generated with `--binder-chain B --n 5`.

Run:

```bash
python scripts/score_sites.py \
  --complex-csv examples/scoring/complex_combined_analysis_results.csv \
  --monomer-csv examples/scoring/monomer_combined_analysis_results.csv \
  --binder-chain B \
  --n 5 \
  --output /tmp/example_sites.csv
```
