#!/usr/bin/env python3
"""Score AlphaFold 3 complex and monomer predictions and keep N sites."""

import argparse
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.scoring.join_metrics import join_af3_runs
from tict_toolkit.scoring.select_n import select_top_n
import pandas as pd


TABLE_NAME = "combined_analysis_results.csv"


def combined_table(prediction_dir: Path, python: str) -> Path:
    """Return the analysis table, running the structure metrics if it is absent."""
    prediction_dir = prediction_dir.resolve()
    table = prediction_dir / TABLE_NAME
    if table.is_file():
        return table
    script = Path(__file__).resolve().parent.parent / "tict_toolkit" / "scoring" / "unified_analysis_runner.py"
    completed = subprocess.run(
        [python, str(script), "--path", str(prediction_dir), "--output-dir", str(prediction_dir)],
        check=False,
    )
    if completed.returncode != 0 or not table.is_file():
        raise SystemExit(
            f"没有得到 {table}。每个位点目录里需要至少 5 个 seed-1_sample*，"
            "每个样本一个 *_model.cif。"
        )
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--complex-dir", required=True, type=Path)
    parser.add_argument("--monomer-dir", required=True, type=Path)
    parser.add_argument("--n", type=int, default=20)
    parser.add_argument("--output", type=Path, default=Path("sites.csv"))
    parser.add_argument("--binder-chain", default="")
    args = parser.parse_args()

    python = sys.executable
    complex_csv = combined_table(args.complex_dir, python)
    monomer_csv = combined_table(args.monomer_dir, python)
    joined = join_af3_runs(pd.read_csv(complex_csv), pd.read_csv(monomer_csv))
    scored = select_top_n(joined, args.n)
    if "site" not in scored.columns:
        chain = args.binder_chain or "?"
        scored.insert(0, "site", scored["folder_name"].map(lambda name: f"{name}:{chain}"))
    scored["structure_reference"] = scored["folder_name"].map(
        lambda name: f"complex={args.complex_dir.resolve() / name};monomer={args.monomer_dir.resolve() / name}"
    )
    front = ["site", "rank", "selected", "pareto_layer", "front", "reason", "structure_reference",
             "SASA", "RMSD", "Dihedral", "folder_name"]
    columns = [column for column in front if column in scored.columns]
    columns += [column for column in scored.columns if column not in columns]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    scored[columns].to_csv(args.output, index=False)
    print(f"Selected {int(scored['selected'].sum())} sites")
    print(args.output.resolve())


if __name__ == "__main__":
    main()
