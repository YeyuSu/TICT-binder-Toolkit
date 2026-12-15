"""Join one complex AF3 table and one monomer AF3 table.

Both tables come from the same analysis script. The dihedral column that
enters selection is dihedral1_mean_final on each side. The selection script
reads the complex dihedral under the header dihedral1_mean.
"""

import pandas as pd

METRIC_COLUMNS = ("avg_sasa", "avg_rmsd", "dihedral1_mean_final")


def join_af3_runs(complex_df: pd.DataFrame, monomer_df: pd.DataFrame, on: str = "folder_name") -> pd.DataFrame:
    """Return one row per shared folder name, with the six selection columns."""
    for label, frame in (("complex", complex_df), ("monomer", monomer_df)):
        missing = [column for column in (on, *METRIC_COLUMNS) if column not in frame.columns]
        if missing:
            raise ValueError(
                f"{label} table is missing {missing}. "
                "Use combined_analysis_results.csv, which contains dihedral1_mean_final."
            )

    left = complex_df[[on, *METRIC_COLUMNS]].rename(columns={"dihedral1_mean_final": "dihedral1_mean"})
    right = monomer_df[[on, *METRIC_COLUMNS]].rename(
        columns={
            "avg_sasa": "monomer_avg_sasa",
            "avg_rmsd": "monomer_avg_rmsd",
            "dihedral1_mean_final": "monomer_dihedral1_mean_final",
        }
    )
    merged = left.merge(right, on=on, how="inner")
    if merged.empty:
        raise ValueError(f"No shared {on} values between the complex and monomer tables")
    return merged
