#!/usr/bin/env python3
"""Join complex and monomer AF3 tables and keep N Pareto-layer sites."""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.scoring.join_metrics import join_af3_runs
from tict_toolkit.scoring.select_n import select_top_n


def _reference(folder_name: str, complex_dir: str, monomer_dir: str) -> str:
    parts = []
    if complex_dir:
        parts.append(f"complex={Path(complex_dir) / folder_name}")
    if monomer_dir:
        parts.append(f"monomer={Path(monomer_dir) / folder_name}")
    return ";".join(parts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--complex-csv", required=True, type=Path)
    parser.add_argument("--monomer-csv", required=True, type=Path)
    parser.add_argument("--n", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--complex-dir", default="", help="AF3 complex directory for this run")
    parser.add_argument("--monomer-dir", default="", help="AF3 monomer directory for this run")
    parser.add_argument("--binder-chain", default="", help="Recorded in the site id when the table has no site column")
    args = parser.parse_args()

    joined = join_af3_runs(
        pd.read_csv(args.complex_csv),
        pd.read_csv(args.monomer_csv),
    )
    scored = select_top_n(joined, args.n)
    if "site" not in scored.columns:
        chain = args.binder_chain or "?"
        scored.insert(0, "site", scored["folder_name"].map(lambda name: f"{name}:{chain}"))
    scored["structure_reference"] = scored["folder_name"].map(
        lambda name: _reference(name, args.complex_dir, args.monomer_dir)
    )
    front = ["site", "rank", "selected", "pareto_layer", "front", "reason", "structure_reference",
             "SASA", "RMSD", "Dihedral", "folder_name"]
    columns = [column for column in front if column in scored.columns]
    columns += [column for column in scored.columns if column not in columns]
    scored = scored[columns]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    scored.to_csv(args.output, index=False)
    kept = int(scored["selected"].sum())
    print(f"Selected {kept} sites")
    print(args.output.resolve())


if __name__ == "__main__":
    main()
