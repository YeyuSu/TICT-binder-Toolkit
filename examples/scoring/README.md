# Scoring Example (Synthetic Fixture)

This directory contains **synthetic** metric tables matching the column schema produced by `tict_toolkit/scoring/unified_analysis_runner.py`. They allow you to verify the site-scoring step without running AlphaFold 3.0.1.

- `complex_combined_analysis_results.csv` — mock complex-state metrics for three candidate sites.
- `monomer_combined_analysis_results.csv` — mock monomer-state metrics for the same three sites.
- `expected_sites.csv` — reference output generated with `--n 2`.

Run:

```bash
python scripts/score_sites.py \
  --complex-csv examples/scoring/complex_combined_analysis_results.csv \
  --monomer-csv examples/scoring/monomer_combined_analysis_results.csv \
  --n 2 \
  --output /tmp/example_sites.csv
```
