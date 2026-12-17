"""Site score from six_rules.py.

Each metric is a sigmoid of its signed margin. The site score is the mean of
those six sigmoids. That mean is an equal-weight average: each weight is 1/6.
Width 0.2 is the value that script stores as the soft score.
"""

import numpy as np
import pandas as pd
from scipy.special import expit

COLUMNS = (
    "monomer_avg_rmsd",
    "avg_rmsd",
    "monomer_avg_sasa",
    "avg_sasa",
    "monomer_dihedral1_mean_final",
    "dihedral1_mean",
)
THRESHOLDS = np.array([2.0, 1.0, 100.0, 50.0, 30.0, 15.0])
DIRECTIONS = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])
WIDTH = 0.2
WEIGHTS = np.full(6, 1.0 / 6.0)


def sigmoid_matrix(frame: pd.DataFrame, width: float = WIDTH) -> np.ndarray:
    """Return one sigmoid per metric, columns in COLUMNS order."""
    missing = [column for column in COLUMNS if column not in frame.columns]
    if missing:
        raise ValueError(f"Missing score columns: {missing}")
    values = frame.loc[:, list(COLUMNS)].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Score columns contain a non-finite value")
    margin = (values / THRESHOLDS - 1.0) * DIRECTIONS
    return expit(margin / width)


def score_frame(frame: pd.DataFrame, n: int, width: float = WIDTH) -> pd.DataFrame:
    """Rank rows by the weighted sigmoid score, high to low, and mark the top n."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be an integer of at least 1")
    soft = sigmoid_matrix(frame, width)
    score = soft @ WEIGHTS
    scored = frame.copy()
    for index, column in enumerate(COLUMNS):
        scored[f"sigmoid_{column}"] = soft[:, index]
    scored["score"] = score
    tie = scored["folder_name"].astype(str) if "folder_name" in scored.columns else pd.Series(np.arange(len(scored)))
    order = np.lexsort((tie.to_numpy(), -score))
    rank = np.empty(len(scored), dtype=int)
    rank[order] = np.arange(1, len(scored) + 1)
    scored["rank"] = rank
    scored["selected"] = rank <= min(n, len(scored))
    scored["reason"] = [
        "score={:.4f}; ".format(value) + " ".join(
            f"{column}={soft[row, index]:.4f}" for index, column in enumerate(COLUMNS)
        )
        for row, value in enumerate(score)
    ]
    return scored.sort_values(["rank", "folder_name"] if "folder_name" in scored.columns else ["rank"])
