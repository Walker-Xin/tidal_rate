"""Marginally bound Kerr orbits. G = c = M_bh = E = 1, x = L_z/L.

The capture radius is a double root. Near it, solving for L at fixed
pericentre avoids the loss of precision in the inverse problem.
Stretching is evaluated at equatorial pericentre.
"""
from __future__ import annotations

import numpy as np

from ..roots import bisect
from .tensor import TidalTensor, default_tensor

EQUATOR = np.pi / 2  # evaluated as a float, exactly as the Wolfram compiled kernel does


def horizon(a):
    """Outer horizon radius r_+ = 1 + sqrt(1 - a^2)."""
    return 1.0 + np.sqrt(1.0 - np.asarray(a, dtype=float) ** 2)


def equatorial_capture(a, prograde: bool):
    """Closed-form equatorial IBSO (r, L) for x = +1 (prograde) or x = -1."""
    s = -1.0 if prograde else 1.0
    root = np.sqrt(1.0 + s * a)
    return 2.0 + s * a + 2.0 * root, 2.0 * (1.0 + root)


def radial_cubic(a, x, ell, r):
    """P(r) for E = 1."""
    return (2 * r**3 - ell**2 * r**2 + 2 * (ell**2 - 2 * a * x * ell + a * a) * r
            - a * a * ell**2 * (1 - x * x))


def radial_cubic_dr(a, x, ell, r):
    """dP/dr for E = 1."""
    return 6 * r**2 - 2 * ell**2 * r + 2 * (ell**2 - 2 * a * x * ell + a * a)


def _capture_equation(a, x, r):
    ell2 = 4 * r**3 / (r * r - a * a * (1 - x * x))
    return ell2 * (1 - r) - 2 * a * x * np.sqrt(ell2) + a * a + 3 * r * r


def capture(a: float, x):
    """IBSO capture boundary (r_cap, L_cap) at inclination(s) x in [-1, 1].

    Evaluated directly by root-solving at every requested x; there is no table.
    """
    x = np.asarray(x, dtype=float)
    if np.any(np.abs(x) > 1):
        raise ValueError("x must lie in [-1, 1]")
    if not 0 <= a < 1:
        raise ValueError("spin must satisfy 0 <= a < 1")
    xb = np.atleast_1d(x)
    r_pro, _ = equatorial_capture(a, prograde=True)
    r_retro, _ = equatorial_capture(a, prograde=False)
    lo = np.full(xb.shape, max(r_pro - 1e-3, 0.5 * (horizon(a) + r_pro)))
    hi = np.full(xb.shape, r_retro + 1e-3)
    r = bisect(lambda rr, m: np.where(m, _capture_equation(a, xb, rr), 0.0), lo, hi)
    ell = np.sqrt(4 * r**3 / (r * r - a * a * (1 - xb * xb)))
    if x.ndim == 0:
        return float(r[0]), float(ell[0])
    return r, ell


def turning_point_l(a: float, x, r):
    """L > 0 whose pericentre is r, on the branch r >= r_cap(x)."""
    x, r = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(r, dtype=float))
    A = 2 * r - r * r - a * a * (1 - x * x)
    B = -4 * a * x * r
    C = 2 * r * (r * r + a * a)
    disc = B * B - 4 * A * C
    if np.any(disc < 0):
        raise ValueError("no real turning-point L (r inside the capture radius?)")
    out = 2 * C / (-B + np.sqrt(disc))
    return float(out) if out.ndim == 0 else out


def pericentre(a: float, x: float, ell: float) -> float:
    """Largest real root of P(r) for a scattering orbit (L > L_cap); NaN if captured.

    Newton iteration started to the right of every root. Right of the largest root
    P is increasing and convex (the inflection point L^2/6 is the mean of the roots),
    so the iteration decreases monotonically onto it.
    """
    roots = np.roots([2.0, -ell**2, 2 * (ell**2 - 2 * a * x * ell + a * a),
                      -a * a * ell**2 * (1 - x * x)])
    real = roots.real[np.abs(roots.imag) <= 1e-9 * np.abs(roots)]
    if real.size == 0 or real.max() <= horizon(a):
        return float("nan")
    r = max(real.max(), ell**2 / 6) * (1 + 1e-6) + 1e-6
    for _ in range(100):
        step = radial_cubic(a, x, ell, r) / radial_cubic_dr(a, x, ell, r)
        if not step > 0:
            break
        r -= step
        if step <= 4e-16 * r:
            break
    return float(r)


def equatorial_velocity(a: float, x, ell, r):
    """(dt, dr, dtheta, dphi) at a turning point r in the equatorial plane (E = 1)."""
    delta = r * r - 2 * r + a * a
    big_t = r * r + a * a - a * x * ell
    dt = (-a * (a - x * ell) + (r * r + a * a) * big_t / delta) / (r * r)
    dtheta = ell * np.sqrt(np.maximum(1 - x * x, 0.0)) / (r * r)
    dphi = (-a + x * ell + a * big_t / delta) / (r * r)
    return dt, np.zeros_like(dt), dtheta, dphi


def stretching(a: float, x, ell, r, tensor: TidalTensor | None = None, check: bool = True):
    """Stretching tidal eigenvalue (> 0) at a turning point (r, L) in the equatorial plane."""
    tensor = default_tensor() if tensor is None else tensor
    x, ell, r = np.broadcast_arrays(*(np.asarray(v, dtype=float) for v in (x, ell, r)))
    dt, dr, dtheta, dphi = equatorial_velocity(a, x, ell, r)
    matrix = tensor.spatial(a, r, EQUATOR, dt, dr, dtheta, dphi)
    if check:
        if not np.all(np.isfinite(matrix)):
            raise FloatingPointError("non-finite tidal tensor")
        asym = np.max(np.abs(matrix - np.swapaxes(matrix, -1, -2)), axis=(-1, -2))
        scale = np.max(np.abs(matrix), axis=(-1, -2))
        if np.any(asym > 1e-9 * scale):
            raise ValueError("tidal tensor is not symmetric")
    values = np.linalg.eigvalsh(matrix)
    out = -values[..., 0]
    if check and np.any(out <= 0):
        raise ValueError("tidal tensor has no stretching (negative) eigenvalue")
    return float(out) if out.ndim == 0 else out


def capture_stretching(a: float, x, tensor: TidalTensor | None = None):
    """Stretching at the IBSO: the critical tide at which x becomes a crossing point."""
    r, ell = capture(a, x)
    return stretching(a, x, ell, r, tensor)
