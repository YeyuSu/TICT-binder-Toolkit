"""Soft gating and Pareto selection for PAPd sites (Figure 2h–j).

Dependencies: Python >=3.9, numpy, pandas, scipy.
CLI: python soft_gate_pareto.py candidates.csv scores.csv --selected front.csv
API: scored = screen_sites(df); selected = scored.loc[scored["front"]]

Each row is one candidate. Supply the six numeric columns in FEATURES.
SASA is in square angstroms, RMSD in angstroms, and angles in degrees
using the same convention as the reference models. No labels are needed.
All rows compete together by default, as in Figure 2. Use group_by to
screen independent candidate pools. Front membership depends on the pool.
The model formalizes expert preferences retrospectively. Its scores are
not calibrated probabilities. No response measurements enter selection.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

# Ordered as monomer/bound pairs. Positive direction favors larger values.
FEATURES = (
    "monomer_avg_sasa", "avg_sasa",
    "monomer_avg_rmsd", "avg_rmsd",
    "monomer_dihedral1_mean_final", "dihedral1_mean",
)
THRESHOLDS = (100.0, 50.0, 2.0, 1.0, 30.0, 15.0)
OBJECTIVES = ("SASA", "RMSD", "Dihedral")


def pareto_front(scores):
    """Return a Boolean mask for non-dominated rows, maximizing every column.

    A dominates B if A >= B everywhere and A > B somewhere. Identical
    rows share membership. Compare full precision values without rounding.
    The incremental skyline uses linear memory and quadratic worst-case time.
    """
    values = np.asarray(scores, dtype=float)
    if values.ndim != 2 or not values.shape[1] or not np.isfinite(values).all():
        raise ValueError("Expected a finite 2D score matrix with at least one column")
    unique, inverse = np.unique(values, axis=0, return_inverse=True)
    # Reverse lexicographic order places any possible dominator first.
    keep = np.zeros(len(unique), dtype=bool)
    skyline = np.empty_like(unique)
    size = 0
    for i in range(len(unique) - 1, -1, -1):
        # Exact duplicates were removed, so >= implies at least one strict >.
        if not np.any(np.all(skyline[:size] >= unique[i], axis=1)):
            keep[i] = True
            skyline[size] = unique[i]
            size += 1
    return keep[inverse.reshape(-1)]


def screen_sites(data, *, width=0.20, thresholds=THRESHOLDS, group_by=None):
    """Return a copy with six soft scores, three pair means and a front flag.

    width is the sigmoid scale relative to each positive threshold T.
    score = sigmoid(direction * (x/T - 1) / width), with score(T) = 0.5.
    Each objective averages the corresponding monomer and bound scores.
    group_by is an optional column name. Output preserves input row order.
    """
    if not data.columns.is_unique:
        raise ValueError("Duplicate column names")
    missing = [c for c in FEATURES if c not in data]
    if missing:
        raise ValueError(f"Missing structural columns: {missing}")
    if group_by is not None and (group_by not in data or data[group_by].isna().any()):
        raise ValueError("Grouping column must exist and contain no missing values")
    t = np.asarray(thresholds, dtype=float)
    if t.shape != (6,) or not np.isfinite(t).all() or (t <= 0).any():
        raise ValueError("Expected six finite positive thresholds in FEATURES order")
    if not np.isfinite(width) or width <= 0:
        raise ValueError("width must be finite and positive")
    x = data[list(FEATURES)].apply(pd.to_numeric, errors="coerce").to_numpy(
        dtype=float, na_value=np.nan
    )
    if not np.isfinite(x).all():
        row, col = np.argwhere(~np.isfinite(x))[0]
        raise ValueError(f"Invalid {FEATURES[col]} at input row {row + 1} (1-based)")
    margins = (x / t - 1) * np.tile([1, -1], 3)
    soft = expit(margins / width)
    objectives = soft.reshape(len(data), 3, 2).mean(axis=2)
    if group_by is None:
        front = pareto_front(objectives)
    else:
        front = np.zeros(len(data), dtype=bool)
        for idx in data.groupby(group_by, sort=False, observed=True).indices.values():
            front[idx] = pareto_front(objectives[idx])
    result = data.copy()
    result[["score_" + c for c in FEATURES]] = soft
    result[list(OBJECTIVES)] = objectives
    result["front"] = front
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path, help="All sites with scores and front flag")
    parser.add_argument("--selected", type=Path, help="Optional CSV of first-front sites")
    parser.add_argument("--group-by", help="Optional column for independent pools")
    parser.add_argument("--width", type=float, default=0.20)
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.input, args.output, args.selected) if p]
    if len(set(paths)) != len(paths):
        parser.error("Input and output paths must be distinct")
    scored = screen_sites(pd.read_csv(args.input), width=args.width, group_by=args.group_by)
    selected = scored.loc[scored["front"]]
    scored.to_csv(args.output, index=False)
    if args.selected:
        selected.to_csv(args.selected, index=False)
    print(f"Pareto front: {len(selected)}/{len(scored)} sites")


if __name__ == "__main__":
    main()
