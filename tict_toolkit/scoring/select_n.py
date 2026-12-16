"""Take N sites from successive Pareto layers.

The soft-gate scores and the first-front definition stay in soft_gate_pareto.py.
This module only walks layers until N rows are filled. A layer that does not
fit entirely is ordered by the sum of its three soft scores, high to low.
That sum is used only to fill the remaining slots.
"""

import numpy as np
import pandas as pd

from tict_toolkit.scoring.soft_gate_pareto import OBJECTIVES, pareto_front, screen_sites


def _layer_numbers(objectives: np.ndarray) -> np.ndarray:
    layers = np.zeros(len(objectives), dtype=int)
    remaining = np.ones(len(objectives), dtype=bool)
    layer = 1
    while remaining.any():
        positions = np.flatnonzero(remaining)
        on_front = pareto_front(objectives[positions])
        if not on_front.any():
            break
        layers[positions[on_front]] = layer
        remaining[positions[on_front]] = False
        layer += 1
    if (layers == 0).any():
        raise ValueError("Pareto layer assignment left some rows unranked")
    return layers


def select_top_n(data: pd.DataFrame, n: int, **screen_kwargs) -> pd.DataFrame:
    """Return screened rows with pareto_layer, rank, selected, and reason.

    n is the number of sites to keep. Rows are taken from layer 1 downward.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be an integer of at least 1")

    scored = screen_sites(data, **screen_kwargs)
    objectives = scored[list(OBJECTIVES)].to_numpy(dtype=float)
    layers = _layer_numbers(objectives)
    sums = objectives.sum(axis=1)
    # Earlier layers first. Within a layer, higher soft-score sum first.
    order = np.lexsort((-sums, layers))
    take = min(n, len(scored))
    chosen = order[:take]

    rank = np.full(len(scored), np.nan)
    rank[chosen] = np.arange(1, take + 1)
    selected = np.zeros(len(scored), dtype=bool)
    selected[chosen] = True

    scored = scored.copy()
    scored["pareto_layer"] = layers
    scored["front"] = layers == 1
    scored["rank"] = rank
    scored["selected"] = selected
    scored["reason"] = [
        (
            f"layer {int(layer)}; SASA={sasa:.4f} RMSD={rmsd:.4f} Dihedral={dihedral:.4f}"
            + ("" if keep else f"; not in top {n}")
        )
        for layer, sasa, rmsd, dihedral, keep in zip(
            layers, objectives[:, 0], objectives[:, 1], objectives[:, 2], selected
        )
    ]
    return scored.sort_values(["rank", "pareto_layer"], na_position="last")
