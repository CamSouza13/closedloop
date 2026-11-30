"""Leak-rate estimation for sealed volumes from tracer decay records.

Model: a well-mixed volume exchanging with ambient air at a constant rate
``k`` and holding no internal source or sink of the tracer, so that
``dC/dt = -k (C - C_ambient)`` and ``ln(C - C_ambient)`` falls linearly in time.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

__all__ = ["LeakFit", "fit_leak_rate"]


@dataclass(frozen=True)
class LeakFit:
    """Fitted exchange rate.

    rate : exchange rate ``k`` (fraction of the volume per unit time).
    rate_stderr : standard error of ``k``.
    half_life : ``ln(2) / k``.
    r_squared : coefficient of determination of the log-linear fit.
    n : number of points used.
    """

    rate: float
    rate_stderr: float
    half_life: float
    r_squared: float
    n: int


def fit_leak_rate(time, concentration, ambient: float = 0.0) -> LeakFit:
    """Fit the exchange rate from a tracer concentration record.

    Points at or below the ambient concentration are excluded because their
    logarithm is undefined. At least three usable points are required.
    """
    t = np.asarray(time, dtype=float)
    c = np.asarray(concentration, dtype=float)
    if t.shape != c.shape or t.ndim != 1:
        raise ValueError("time and concentration must be 1-D arrays of equal length")
    excess = c - ambient
    keep = np.isfinite(t) & np.isfinite(excess) & (excess > 0)
    if keep.sum() < 3:
        raise ValueError("need at least three points above the ambient concentration")
    fit = stats.linregress(t[keep], np.log(excess[keep]))
    k = -float(fit.slope)
    return LeakFit(
        rate=k,
        rate_stderr=float(fit.stderr),
        half_life=float(np.log(2) / k) if k > 0 else float("inf"),
        r_squared=float(fit.rvalue**2),
        n=int(keep.sum()),
    )
