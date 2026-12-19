"""Steady loss-cone transport with a unit reservoir at R = 1.

Lambda = 0 gives independent Bessel slices. At infinite mixing only the
DF is angle-independent. Count losses against the full boundary in x.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
from numpy.polynomial import Chebyshev
from scipy import sparse
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import splu
from scipy.special import i0e, i1e

from ..roots import bisect
from .grid import Grid

INF = float("inf")


@dataclass
class SinkResult:
    lam: float
    method: str
    x_faces: np.ndarray
    flux: dict                      # region -> cell-averaged dF/dx (R < R_region)
    total: float                    # F over the 'lc' region
    distribution: np.ndarray | None = None
    diagnostics: dict = field(default_factory=dict)

    @property
    def k(self):
        return np.diff(self.x_faces)

    @property
    def profile(self):
        """Unit-mean angular profile 2 (dF/dx) / F."""
        return 2 * self.flux["lc"] / self.total

    def hemispheres(self, region: str = "lc"):
        x = 0.5 * (self.x_faces[:-1] + self.x_faces[1:])
        v = self.k * self.flux[region]
        return float(v[x < 0].sum()), float(v[x > 0].sum())

    def coarsened(self, x_faces, region: str = "lc"):
        """Cell averages of dF/dx on coarser angular cells whose faces are a subset of ours."""
        cum = np.r_[0.0, np.cumsum(self.k * self.flux[region])]
        idx = np.searchsorted(self.x_faces, x_faces)
        if not np.allclose(self.x_faces[idx], x_faces, rtol=0, atol=1e-14):
            raise ValueError("angular cells are not nested")
        return np.diff(cum[idx]) / np.diff(x_faces)

    @property
    def ratio(self):
        """F- / F+ over the loss cone."""
        minus, plus = self.hemispheres()
        return minus / plus


def solve(grid: Grid, lam: float, method: str = "auto") -> SinkResult:
    lam = float(lam)
    if not lam >= 0:
        raise ValueError("Lambda must be >= 0 or infinity")
    if method == "auto":
        method = "analytic" if lam == 0 else "ode" if lam == INF else "fv"
    start = time.perf_counter()
    if method == "analytic":
        if lam != 0:
            raise ValueError("the analytic route is Lambda = 0 only")
        result = _analytic(grid)
    elif method == "ode":
        if lam != INF:
            raise ValueError("the ODE route is Lambda -> infinity only")
        result = _monopole_ode(grid)
    elif method == "fv":
        result = _monopole_fv(grid) if lam == INF else _fv(grid, lam)
    else:
        raise ValueError(f"unknown method {method!r}")
    result.diagnostics["seconds"] = time.perf_counter() - start
    return result


# --------------------------------------------------------------------- 2D FV

def _fv(grid: Grid, lam: float) -> SinkResult:
    A, rhs = grid.matrix(lam)
    lu = splu(A)
    f = lu.solve(rhs)
    losses = {r: grid.loss_operator(r, lam) for r in grid.moments}
    flux = {r: grid.flux(f, r, losses[r]) for r in grid.moments}
    total = float(np.sum(grid.k * flux["lc"]))
    supply = grid.supply(f)
    return SinkResult(lam, "fv", grid.x_faces, flux, total, f.reshape(grid.nr, grid.nx), {
        "supply_minus_loss_relative": (supply - total) / total,
        "residual_relative": float(np.abs(A @ f - rhs).max() / np.abs(rhs).max()),
        "f_min": float(f.min()), "f_max": float(f.max()),
        "unknowns": int(f.size), "nnz": int(A.nnz), "lu_fill": int(lu.L.nnz + lu.U.nnz),
        **grid.describe()})


def _monopole_fv(grid: Grid) -> SinkResult:
    """Lambda -> infinity as a 1D finite-volume problem with the x-averaged sink."""
    nr, nx = grid.nr, grid.nx
    L = grid.loss_operator("lc", INF)
    # f(i, j) = f_i: the x-sum of the loss acting on a column-constant field
    E = sparse.kron(sparse.identity(nr), np.ones((nx, 1)), format="csr")    # (nr*nx, nr)
    S = sparse.kron(sparse.identity(nr), np.ones((1, nx)), format="csr")    # sum over j
    A = (grid.K_R + (S @ L @ E) / (2 * grid.mu)).tocsc()
    f1 = splu(A).solve(grid.source)
    f = np.repeat(f1, nx)
    flux = {r: grid.flux(f, r, lam=INF) for r in grid.moments}
    total = float(np.sum(grid.k * flux["lc"]))
    supply = 2 * float(grid.source[-1] * (1 - f1[-1]))
    return SinkResult(INF, "fv", grid.x_faces, flux, total, f1, {
        "supply_minus_loss_relative": (supply - total) / total,
        "f_min": float(f1.min()), "unknowns": nr, **grid.describe()})


# --------------------------------------------------------------- Lambda = 0

def log_primitive_ratio(z, z_ref):
    """ln[P(c)/P(b)] for z = 2 sqrt(c/mu), z_ref = 2 sqrt(b/mu); P(R) = sqrt(R mu) I1(2 sqrt(R/mu))."""
    return (z - z_ref) + np.log(z / z_ref) + np.log(i1e(z) / i1e(z_ref))


def slice_flux(b, mu):
    """Exact Lambda = 0 rate per unit x for a slice with boundary R = b."""
    z = 2 * np.sqrt(b / mu)
    return 1.0 / (-np.log(b) + 2 * i0e(z) / (z * i1e(z)))


def _analytic(grid: Grid) -> SinkResult:
    b = grid.r0 * grid.shapes["lc"]
    z_lc = 2 * np.sqrt(b / grid.mu)
    f_lc = slice_flux(b, grid.mu)
    flux = {}
    for r, shape in grid.shapes.items():
        nodes = f_lc if r == "lc" else f_lc * np.exp(
            log_primitive_ratio(2 * np.sqrt(grid.r0 * shape / grid.mu), z_lc))
        flux[r] = np.sum(grid.w_nodes * nodes, axis=1) / grid.k
    total = float(np.sum(grid.k * flux["lc"]))
    return SinkResult(0.0, "analytic", grid.x_faces, flux, total, None, {})


# ------------------------------------------------------- Lambda -> infinity

def _cheb_fit(func, domain, tol=1e-14, degrees=(16, 32, 64, 128, 256)):
    """Chebyshev interpolant of a smooth function, degree raised until the tail is < tol."""
    for deg in degrees:
        c = Chebyshev.interpolate(func, deg, domain=domain)
        scale = max(np.abs(c.coef).max(), 1e-300)
        if np.abs(c.coef[-3:]).max() <= tol * scale:
            return c, deg, float(np.abs(c.coef[-3:]).max() / scale)
    raise RuntimeError(f"Chebyshev fit did not converge on {domain}")


class MonotoneBoundary:
    """u_lc(x) = ln(R_lc(x)/R0) as Chebyshev series on smooth pieces, split at extrema."""

    FLAT = 1e-12      # a piece whose u varies less than this is a plateau

    def __init__(self, shape_fn, kinks):
        self.pieces = []           # (a, b, proxy, increasing)
        self.fit_tail = 0.0
        cuts = np.unique(np.r_[-1.0, np.asarray(kinks, float), 1.0])
        for a, b in zip(cuts[:-1], cuts[1:]):
            proxy, _, tail = _cheb_fit(lambda x: np.log(shape_fn(x)), [a, b])
            self.fit_tail = max(self.fit_tail, tail)
            sample = proxy(np.linspace(a, b, 257))
            if np.ptp(sample) <= self.FLAT * (1 + np.abs(sample).max()):
                self.pieces.append((a, b, proxy, True))
                continue
            d = proxy.deriv()
            ext = [r.real for r in d.roots() if abs(r.imag) < 1e-12 and a < r.real < b]
            ends = np.unique(np.r_[a, ext, b])
            for lo, hi in zip(ends[:-1], ends[1:]):
                self.pieces.append((lo, hi, proxy, proxy(hi) > proxy(lo)))
        values = np.sort([p[2](e) for p in self.pieces for e in p[:2]])
        keep = np.r_[True, np.diff(values) > self.FLAT * (1 + np.abs(values[1:]))]
        self.breakpoints = values[keep]

    def theta(self, u):
        """(1/2) |{x : u_lc(x) > u}| for an array of u."""
        u = np.asarray(u, dtype=float)
        total = np.zeros(u.shape)
        for lo, hi, p, inc in self.pieces:
            pa, pb = p(lo), p(hi)
            lo_u, hi_u = min(pa, pb), max(pa, pb)
            whole = u <= lo_u
            part = (u > lo_u) & (u < hi_u)
            total[whole] += hi - lo
            if part.any():
                up, sign = u[part], (1.0 if inc else -1.0)
                # bisect needs g(lo) > 0 > g(hi): g = u - p(x) if increasing, p(x) - u if not
                xs = bisect(lambda xx, m: np.where(m, sign * (up - p(xx)), 0.0),
                            np.full(up.shape, lo), np.full(up.shape, hi))
                total[part] += (hi - xs) if inc else (xs - lo)
        return 0.5 * total


def _monopole_ode(grid: Grid, rtol: float = 1e-12) -> SinkResult:
    q, r0 = grid.q, grid.r0
    mono = MonotoneBoundary(grid.boundary.regions["lc"], grid.boundary.kinks)
    u_nodes = np.log(grid.shapes["lc"])
    bps = mono.breakpoints
    u_low, u_high = float(bps[0]), float(bps[-1])
    # u at the quadrature nodes must lie in [u_low, u_high] up to the proxy accuracy
    z_low = 2 * np.sqrt(np.exp(u_low) / q)
    w0 = 0.5 * z_low * i1e(z_low) / i0e(z_low)
    y = np.array([0.0, w0, np.log(w0)])          # ln f, w, ln P at u_low (f(u_low) = 1)
    segments, theta_tail, steps = [], 0.0, 0
    for a, b in zip(bps[:-1], bps[1:]):
        if b - a < 1e-14:
            continue
        u_of = lambda phi, a=a, b=b: a + (b - a) * 0.5 * (1 - np.cos(phi))
        th, _, tail = _cheb_fit(lambda phi: mono.theta(u_of(phi)), [0, np.pi], tol=1e-13)
        theta_tail = max(theta_tail, tail)

        def rhs(phi, yy, a=a, b=b, th=th):
            u = a + (b - a) * 0.5 * (1 - np.cos(phi))
            du = (b - a) * 0.5 * np.sin(phi)
            lnf, w, lnp = yy
            rate = np.exp(u) / q
            return [w * du, (rate * th(phi) - w * w) * du, rate * np.exp(lnf - lnp) * du]

        sol = solve_ivp(rhs, (0.0, np.pi), y, method="DOP853", rtol=rtol,
                        atol=rtol * np.maximum(np.abs(y), 1.0), dense_output=True)
        if not sol.success:
            raise RuntimeError(f"monopole ODE failed on [{a}, {b}]: {sol.message}")
        steps += sol.t.size
        segments.append((a, b, sol))
        y = sol.y[:, -1]
    lnf_h, w_h, _ = y
    u_top = -np.log(r0)
    ln_f_top = lnf_h + np.log1p(w_h * (u_top - u_high))

    edges = np.array([seg[0] for seg in segments] + ([segments[-1][1]] if segments else []))

    def ln_p(u):
        """ln P(u) with f(u_low) = 1: analytic below u_low, the ODE segments above."""
        u = np.asarray(u, dtype=float)
        out = np.full(u.shape, np.nan)
        below = u <= u_low
        z = 2 * np.sqrt(np.exp(u[below]) / q)
        out[below] = (np.log(0.5 * z) + np.log(i1e(z)) + z) - (np.log(i0e(z_low)) + z_low)
        above = ~below
        if not segments:
            out[above] = np.log(w0)
            return out
        which = np.clip(np.searchsorted(edges, u[above]) - 1, 0, len(segments) - 1)
        vals = np.empty(which.shape)
        for n, (a, b, sol) in enumerate(segments):
            m = which == n
            if m.any():
                uu = np.clip(u[above][m], a, b)
                vals[m] = sol.sol(np.arccos(np.clip(1 - 2 * (uu - a) / (b - a), -1, 1)))[2]
        out[above] = vals
        return out

    flux = {}
    for r, shape in grid.shapes.items():
        nodes = np.exp(ln_p(np.log(shape)) - ln_f_top)
        flux[r] = np.sum(grid.w_nodes * nodes, axis=1) / grid.k
    total = float(np.sum(grid.k * flux["lc"]))
    supply = 2 * w_h * np.exp(lnf_h - ln_f_top)
    return SinkResult(INF, "ode", grid.x_faces, flux, total, None, {
        "supply_minus_loss_relative": float((supply - total) / total),
        "boundary_fit_tail": mono.fit_tail, "theta_fit_tail": theta_tail,
        "segments": len(segments), "ode_steps": int(steps),
        "u_nodes_outside_band": float(max(u_low - u_nodes.min(), u_nodes.max() - u_high, 0.0))})
