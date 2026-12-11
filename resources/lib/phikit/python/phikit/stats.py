"""Canonical statistical helpers and headless plotting setup for Phi plugins."""
from __future__ import annotations

import math
import os
from typing import Any, Sequence


def bh_fdr(pvals: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjustment matching R p.adjust(p, method='BH').

    Preserves NaN entries at their original positions and adjusts finite p-values
    over the count of finite entries (matching R's p.adjust behavior).
    """
    vals = [float(v) for v in pvals]
    n_total = len(vals)
    if n_total == 0:
        return []

    finite_idx = [i for i, v in enumerate(vals) if not math.isnan(v)]
    n = len(finite_idx)
    if n == 0:
        return [math.nan] * n_total

    order = sorted(finite_idx, key=lambda i: vals[i])
    adjusted = [0.0] * n
    running_min = 1.0
    for rank_rev in range(n - 1, -1, -1):
        rank = rank_rev + 1
        idx = order[rank_rev]
        val = vals[idx] * n / rank
        if val < running_min:
            running_min = val
        adjusted[rank_rev] = max(0.0, min(1.0, running_min))

    out = [math.nan] * n_total
    for rank_rev, orig_idx in enumerate(order):
        out[orig_idx] = adjusted[rank_rev]
    return out


def setup_matplotlib() -> Any:
    """Configure headless Agg backend and return matplotlib.pyplot."""
    os.environ.setdefault("MPLBACKEND", "Agg")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt
