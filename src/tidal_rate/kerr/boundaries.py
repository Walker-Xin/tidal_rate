"""Kerr loss boundaries in units of G M_bh / c. Masses are in solar units.

Nonplunging disruption requires S_cap(x) > tide. At high spin the maximum
can lie away from the pole, giving two crossings and a detached interval.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.polynomial.legendre import leggauss, legval
from scipy.optimize import brentq, minimize_scalar

from ..constants import C_SI, GM_SUN_SI, R_SUN_SI, SOLAR_STAR, Star
from ..roots import bisect
from . import orbits
from .tensor import TidalTensor, default_tensor


def critical_tide(mbh: float, star: Star = SOLAR_STAR) -> float:
    """Self-gravity threshold eta G M_star / R_star^3 in units G = c = M_bh = 1."""
    return float(star.eta * (GM_SUN_SI * star.mass) * (GM_SUN_SI * mbh) ** 2
                 / (C_SI**6 * (R_SUN_SI * star.radius) ** 3))


def mass_from_tide(tide: float, star: Star = SOLAR_STAR) -> float:
    """Black-hole mass [M_sun] whose critical tide equals ``tide``."""
    return float(np.sqrt(tide * C_SI**6 * (R_SUN_SI * star.radius) ** 3
                         / (star.eta * star.mass * GM_SUN_SI**3)))


def tde_root(a: float, x, tide: float, tensor: TidalTensor | None = None):
    """(r_tde, L_tde) at inclination(s) x; NaN where S_cap(x) <= tide (no disruption)."""
    tensor = default_tensor() if tensor is None else tensor
    x = np.asarray(x, dtype=float)
    xb = np.atleast_1d(x)
    r_cap, l_cap = orbits.capture(a, xb)
    s_cap = orbits.stretching(a, xb, l_cap, r_cap, tensor)
    ok = s_cap > tide
    r_out = np.full(xb.shape, np.nan)
    if ok.any():
        xs, lo = xb[ok], r_cap[ok]

        def f(r, m):
            out = np.zeros(r.shape)
            out[m] = orbits.stretching(a, xs[m], orbits.turning_point_l(a, xs[m], r[m]),
                                       r[m], tensor) - tide
            return out

        hi = lo * 2.0
        for _ in range(60):
            above = f(hi, np.ones(hi.shape, bool)) > 0
            if not above.any():
                break
            hi[above] *= 1.5
        else:
            raise RuntimeError("tde_root: failed to bracket")
        r_out[ok] = bisect(f, lo, hi)
    l_out = np.full(xb.shape, np.nan)
    l_out[ok] = orbits.turning_point_l(a, xb[ok], r_out[ok])
    if x.ndim == 0:
        return float(r_out[0]), float(l_out[0])
    return r_out, l_out


def _gauss_pieces(func, pieces, n):
    """sum over pieces of int func dx with n-point Gauss-Legendre per piece."""
    nodes, weights = leggauss(n)
    total = 0.0
    for lo, hi in pieces:
        half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        total = total + half * (func(mid + half * nodes) @ weights)
    return total


@dataclass(frozen=True)
class Quadrature:
    """A quadrature value with an n-vs-2n error estimate."""
    value: float | np.ndarray
    error: float | np.ndarray
    nodes_per_piece: int


@dataclass
class HillsThresholds:
    """Critical tides and masses at which the crossing structure changes (one spin)."""
    spin: float
    star: Star
    tide_onset: float       # S_cap(-1)
    tide_polar: float       # S_cap(0)
    tide_prograde: float    # S_cap(+1)
    tide_hills: float       # max_x S_cap(x)
    x_hills: float          # argmax (1.0 if the maximum is at the prograde pole)

    @property
    def mass_onset(self): return mass_from_tide(self.tide_onset, self.star)
    @property
    def mass_polar(self): return mass_from_tide(self.tide_polar, self.star)
    @property
    def mass_prograde(self): return mass_from_tide(self.tide_prograde, self.star)
    @property
    def mass_hills(self): return mass_from_tide(self.tide_hills, self.star)


def _peak(a, tensor):
    """argmax and max of S_cap on [-1, 1], after checking S_cap is unimodal."""
    s = lambda z: orbits.capture_stretching(a, z, tensor)
    grid = np.linspace(-1.0, 1.0, 201)
    values = orbits.capture_stretching(a, grid, tensor)
    k = int(np.argmax(values))
    tol = 1e-12 * values.max()
    if np.any(np.diff(values[:k + 1]) < -tol) or np.any(np.diff(values[k:]) > tol):
        raise ValueError(f"S_cap(x) is not unimodal at a = {a}")
    if k == len(grid) - 1 or np.ptp(values) <= tol:
        return 1.0, float(s(1.0))
    lo, hi = grid[max(k - 1, 0)], grid[k + 1]
    res = minimize_scalar(lambda z: -s(z), bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-11})
    x_pk, s_pk = float(res.x), float(-res.fun)
    if s(1.0) >= s_pk:
        return 1.0, float(s(1.0))
    return x_pk, s_pk


def hills_thresholds(a: float, star: Star = SOLAR_STAR,
                     tensor: TidalTensor | None = None) -> HillsThresholds:
    tensor = default_tensor() if tensor is None else tensor
    s = lambda z: float(orbits.capture_stretching(a, z, tensor))
    x_pk, s_pk = _peak(a, tensor)
    return HillsThresholds(a, star, s(-1.0), s(0.0), s(1.0), s_pk, x_pk)


def disruption_interval(a: float, tide: float, tensor: TidalTensor | None = None):
    """(x1, x2) where S_cap(x) > tide, or None above the Hills mass."""
    tensor = default_tensor() if tensor is None else tensor
    g = lambda z: float(orbits.capture_stretching(a, z, tensor)) - tide
    x_pk, s_pk = _peak(a, tensor)
    if s_pk <= tide:
        return None
    x1 = -1.0 if g(-1.0) > 0 else brentq(g, -1.0, x_pk, xtol=1e-15, rtol=1e-15)
    x2 = 1.0 if g(1.0) > 0 else brentq(g, x_pk, 1.0, xtol=1e-15, rtol=1e-15)
    return float(x1), float(x2)


@dataclass
class KerrBoundary:
    """Capture and disruption boundaries for one (spin, M_bh, star).

    ``l_cap``, ``l_tde`` and ``l_lc`` are evaluated by direct root solves at the
    requested x. ``l_tde`` is NaN outside the disruption interval, and
    ``l_lc = max(L_cap, L_tde)``.
    """
    spin: float
    mbh: float
    star: Star = SOLAR_STAR
    tensor: TidalTensor = field(default_factory=default_tensor, repr=False)

    def __post_init__(self):
        self.tide = critical_tide(self.mbh, self.star)
        self.interval = disruption_interval(self.spin, self.tide, self.tensor)
        self._means: dict[tuple[str, int], Quadrature] = {}

    # boundary values -------------------------------------------------------
    def l_cap(self, x):
        return orbits.capture(self.spin, x)[1]

    def l_tde(self, x):
        x = np.asarray(x, dtype=float)
        if self.interval is None:
            return np.full(x.shape, np.nan) if x.ndim else float("nan")
        xb = np.atleast_1d(x)
        out = np.full(xb.shape, np.nan)
        # at an interior endpoint (a kink) L_tde meets L_cap exactly; a pole is an
        # ordinary point of the interval when it disrupts
        kink = np.isin(xb, self.kinks)
        root = (xb >= self.interval[0]) & (xb <= self.interval[1]) & ~kink
        if root.any():
            out[root] = tde_root(self.spin, xb[root], self.tide, self.tensor)[1]
        if kink.any():
            out[kink] = self.l_cap(xb[kink])
        return float(out[0]) if x.ndim == 0 else out

    def l_lc(self, x):
        cap, tde = self.l_cap(x), self.l_tde(x)
        return np.fmax(cap, tde) if np.ndim(cap) else float(np.fmax(cap, tde))

    def l(self, which: str, x):
        return {"cap": self.l_cap, "tde": self.l_tde, "lc": self.l_lc}[which](x)

    # geometry ----------------------------------------------------------------
    @property
    def kinks(self) -> tuple[float, ...]:
        """Interior x where L_lc(x) has a kink (x_cross, and x2 in the island)."""
        if self.interval is None:
            return ()
        return tuple(e for e in self.interval if -1 < e < 1)

    @property
    def x_cross(self) -> float | None:
        """Lower crossing; -1 if every retrograde inclination disrupts; None above Hills."""
        return None if self.interval is None else self.interval[0]

    def pieces(self, which: str):
        """Smooth pieces of L_which on [-1, 1]."""
        if which == "tde":
            if self.interval is None:
                raise ValueError("no disruption boundary above the Hills mass")
            return [self.interval]
        cuts = [-1.0, *self.kinks, 1.0]
        return list(zip(cuts[:-1], cuts[1:]))

    def _full_range(self, which):
        if which == "tde" and self.interval != (-1.0, 1.0):
            raise ValueError("L_tde does not exist at every x; use 'lc'")

    # quadratures --------------------------------------------------------------
    def mean_l2(self, which: str = "lc", n: int = 32) -> Quadrature:
        """<L_which^2>_x = (1/2) int_{-1}^{1} L_which^2 dx."""
        self._full_range(which)
        if (which, n) not in self._means:
            f = lambda z: self.l(which, z) ** 2
            lo = 0.5 * _gauss_pieces(f, self.pieces(which), n)
            hi = 0.5 * _gauss_pieces(f, self.pieces(which), 2 * n)
            self._means[which, n] = Quadrature(float(hi), float(abs(hi - lo)), 2 * n)
        return self._means[which, n]

    def shape(self, which: str, x, norm: str | None = None):
        """R_which(x) / R0 = L_which^2(x) / <L_norm^2>_x (norm defaults to ``which``)."""
        return self.l(which, x) ** 2 / self.mean_l2(norm or which).value

    def loss_boundary(self, regions=("lc",), norm: str = "lc"):
        """Shapes R/R0 = L_region^2 / <L_norm^2>_x for transport, with this boundary's kinks.

        Kerr capture alone (Fig. 2): regions=("lc",) with no disruption interval, or
        use ``capture_only`` below. Hills problems: regions=("lc", "cap"), norm="lc".
        """
        from ..transport.grid import LossBoundary
        mean = self.mean_l2(norm).value
        fns = {r: _cached(lambda x, r=r: self.l(r, x) ** 2 / mean) for r in regions}
        return LossBoundary(fns, kinks=self.kinks)

    @staticmethod
    def capture_only(spin: float):
        """Fig. 2 geometry: the loss region is R < R_cap(x) = R0 L_cap^2 / <L_cap^2>_x."""
        from ..transport.grid import LossBoundary
        b = KerrBoundary(spin, 1.0)        # mass irrelevant for capture
        mean = b.mean_l2("cap").value
        return LossBoundary({"lc": _cached(lambda x: b.l_cap(x) ** 2 / mean)})

    def legendre(self, which: str = "tde", lmax: int = 4, n: int = 32) -> Quadrature:
        """c_l of L_which^2 / <L_which^2>_x = sum_l c_l P_l(x), for l = 0..lmax (c_0 = 1)."""
        self._full_range(which)
        mean = self.mean_l2(which, n).value
        ells = np.arange(lmax + 1)

        def f(z):
            basis = np.array([legval(z, np.eye(lmax + 1)[k]) for k in ells])
            return basis * (self.l(which, z) ** 2 / mean)

        lo = (2 * ells + 1) / 2 * _gauss_pieces(f, self.pieces(which), n)
        hi = (2 * ells + 1) / 2 * _gauss_pieces(f, self.pieces(which), 2 * n)
        return Quadrature(hi, np.abs(hi - lo), 2 * n)


def _cached(fn, maxsize: int = 64):
    """Memoise a shape function on the exact bytes of its x array.

    Energy integrals evaluate the same boundary at the same angular nodes for
    every energy node; only R0 and q change. Values are exact copies.
    """
    store: dict = {}

    def wrapped(x):
        x = np.asarray(x, dtype=float)
        key = (x.shape, x.tobytes())
        if key not in store:
            if len(store) >= maxsize:
                store.pop(next(iter(store)))
            store[key] = np.array(fn(x), dtype=float)
        return store[key].copy()

    return wrapped


def capture_ratio(a: float) -> float:
    """R_cap^max / R_cap^min = (L_cap(-1) / L_cap(+1))^2 (closed form, equatorial IBSOs)."""
    _, l_retro = orbits.equatorial_capture(a, prograde=False)
    _, l_pro = orbits.equatorial_capture(a, prograde=True)
    return float((l_retro / l_pro) ** 2)
