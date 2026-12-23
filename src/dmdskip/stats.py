"""Rank statistics, in one place.

Seven scripts in this repository had grown their own copy of Spearman's rho.
Four of them ranked by ``sorted(range(n), key=...)`` and took the sort position
as the rank, which breaks ties by array index instead of averaging them.

That is not a rounding difference. A column that is mostly a single repeated
value - a splice-disrupting-variant rate that is zero for most windows, a
measurement count of 1 for most exons, a feature that is absent from most rows
- becomes, under index tie-breaking, the identity permutation of whatever order
the rows happen to be in. Correlate that against anything ordered the same way,
such as position along an exon, and a correlation appears out of nothing. The
MFASS window test produced rho **+0.917** that way; tie-averaged it is +0.008.

Average ranks are what Spearman's rho is defined on, so this module is the only
implementation the repository should use.
"""

from __future__ import annotations

import statistics as st
from collections.abc import Sequence

__all__ = ["ranks", "spearman", "partial_spearman"]


def ranks(values: Sequence[float]) -> list[float]:
    """Tie-averaged ranks, zero-based.

    Tied values all receive the mean of the positions they span, so a column
    of identical values ranks flat rather than in input order.
    """
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    out = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        average = (i + j) / 2.0
        for k in range(i, j + 1):
            out[order[k]] = average
        i = j + 1
    return out


def spearman(a: Sequence[float], b: Sequence[float]) -> float:
    """Spearman's rho. NaN when either input has no variation left to rank."""
    if len(a) != len(b):
        raise ValueError(f"length mismatch: {len(a)} vs {len(b)}")
    if len(a) < 3:
        return float("nan")
    ra, rb = ranks(a), ranks(b)
    ma, mb = st.mean(ra), st.mean(rb)
    numerator = sum((ra[i] - ma) * (rb[i] - mb) for i in range(len(a)))
    denominator = (
        sum((v - ma) ** 2 for v in ra) * sum((v - mb) ** 2 for v in rb)
    ) ** 0.5
    return numerator / denominator if denominator else float("nan")


def partial_spearman(
    a: Sequence[float], b: Sequence[float], control: Sequence[float]
) -> float:
    """Rank correlation of ``a`` and ``b`` with ``control`` held constant.

    NaN when the control is perfectly collinear with either variable: that is
    0/0, and it should surface rather than be reported as zero association.
    """
    rab = spearman(a, b)
    rac = spearman(a, control)
    rbc = spearman(b, control)
    denominator = ((1 - rac**2) * (1 - rbc**2)) ** 0.5
    return (rab - rac * rbc) / denominator if denominator else float("nan")
