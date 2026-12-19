"""Shared root-finding helpers (no physics)."""
from __future__ import annotations

import numpy as np


def bisect(f, lo, hi, maxiter: int = 200):
    """Vectorised bisection to adjacent floats.

    ``f`` maps an array of points to values. Each component of ``f(lo)`` must
    be > 0 and of ``f(hi)`` < 0 (or exactly zero at an endpoint, which is then
    returned). Returns the bracket midpoint at convergence.
    """
    lo = np.array(lo, dtype=float, copy=True)
    hi = np.array(hi, dtype=float, copy=True)
    lo, hi = np.broadcast_arrays(lo, hi)
    lo, hi = lo.copy(), hi.copy()
    f_lo, f_hi = np.asarray(f(lo, np.ones(lo.shape, bool))), np.asarray(f(hi, np.ones(hi.shape, bool)))
    if np.any(f_lo < 0) or np.any(f_hi > 0):
        raise ValueError("bisect: root not bracketed (need f(lo) >= 0 >= f(hi))")
    out = np.where(f_lo == 0, lo, np.where(f_hi == 0, hi, np.nan))
    active = np.isnan(out)
    for _ in range(maxiter):
        if not active.any():
            break
        mid = 0.5 * (lo + hi)
        done = active & ((mid == lo) | (mid == hi))
        out[done] = mid[done]
        active &= ~done
        if not active.any():
            break
        value = np.asarray(f(mid, active))
        hit = active & (value == 0)
        out[hit] = mid[hit]
        active &= ~hit
        go_right = active & (value > 0)
        go_left = active & (value < 0)
        lo[go_right] = mid[go_right]
        hi[go_left] = mid[go_left]
    if active.any():
        raise RuntimeError("bisect: no convergence")
    return out
