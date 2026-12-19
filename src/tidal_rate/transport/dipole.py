"""First-order response to R_lc = R0 (1 + eps x).

The P1 eigenvalue is -Lambda/4. Differentiating the event flux requires
both L df/deps and (dL/deps) f. Scaled Bessel functions avoid overflow.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy import sparse
from scipy.integrate import quad
from scipy.sparse.linalg import splu
from scipy.special import ive

from . import periodic, sink
from .grid import Grid, GridSpec, LossBoundary

INF = float("inf")


def sink_response(q: float, r0: float, lam: float):
    """Analytic steady-sink (spherical total F0, dipole slope A_Lambda)."""
    z = 2 / np.sqrt(q)
    ell = np.log(1 / r0)
    alpha = np.sqrt(lam)
    eta = np.sqrt(q) * ive(0, z) / ive(1, z)
    exterior = alpha / (2 * np.tanh(alpha * ell / 2)) if alpha else 1 / ell
    k = alpha / 2 + z / 2 * ive(alpha + 1, z) / ive(alpha, z)
    interior = 0.0
    if alpha:
        def integrand(d):
            u = z - d
            return np.exp(-d) * ive(alpha, u) / (u * ive(alpha, z))
        interior = lam / 2 * quad(integrand, 0, min(z, 60), epsabs=1e-13, epsrel=1e-12, limit=200)[0]
    return 2 / (ell + eta), (eta / q) * (exterior + interior) / (exterior + k)


# ----------------------------------------------------------- discrete tangents

def spherical_grid(r0: float, q: float, spec: GridSpec) -> Grid:
    """Centre the boundary in a cell so the leading position error cancels in the tangent."""
    spec = replace(spec, n_x=2, x_refine=1, offset=0.5)
    return Grid(LossBoundary({"lc": lambda x: np.ones_like(np.asarray(x, float))}), r0, q, spec)


@dataclass
class Radial:
    """1D (per unit x) operators of a spherical grid, and the boundary derivative."""
    M: np.ndarray
    K: sparse.csr_matrix
    L: sparse.csr_matrix
    h: np.ndarray
    dL: callable          # f0 -> d(loss)/d(eps) per unit x (mass units)


def radial_operators(g: Grid, lam: float) -> Radial:
    nr, nx = g.nr, g.nx
    E = sparse.kron(sparse.identity(nr), np.ones((nx, 1)), format="csr")
    S = sparse.kron(sparse.identity(nr), np.ones((1, nx)), format="csr")
    L = (S @ g.loss_operator("lc", lam) @ E) / 2.0
    m = g.moments["lc"]
    s_b = np.log(g.r0)
    cell = int(np.searchsorted(g.s_faces, s_b) - 1)
    if not (m.cut[cell].all() and 0 < m.w0[cell, 0] < g.dR[cell] * g.k[0]):
        raise ValueError("the boundary must lie strictly inside a radial cell")
    alpha_s = 1.0
    if g.spec.cut_cell == "linear":
        alpha_s = float(g._limiters(m, lam)[0][cell, 0])
        g._gradients()
    lo, hi, _, _ = g._neighbours if g.spec.cut_cell == "linear" else (None, None, None, None)

    def dL(f0):
        """d/d eps of the cell loss, per unit x: R0 * f0 reconstructed at the boundary."""
        out = np.zeros(nr)
        value = f0[cell]
        if g.spec.cut_cell == "linear":
            grad = (f0[hi[cell]] - f0[lo[cell]]) / (g.s[hi[cell]] - g.s[lo[cell]])
            value = value + alpha_s * grad * (s_b - g.s[cell])
        out[cell] = g.r0 * value
        return out

    return Radial(g.dR.copy(), g.K_R, L.tocsr(), g.h.copy(), dL)


def sink_tangent(q: float, r0: float, lam: float, spec: GridSpec):
    """Discrete steady-sink (F0, A) by the P1 tangent of the 1D scheme."""
    g = spherical_grid(r0, q, spec)
    op = radial_operators(g, lam)
    mu = g.mu
    f0 = splu((op.K + op.L / mu).tocsc()).solve(g.source)
    A1 = (op.K + (lam / 4) * sparse.diags(op.h) + op.L / mu).tocsc()
    f1 = splu(A1).solve(-op.dL(f0) / mu)
    F0 = float(np.sum(op.L @ f0)) / mu
    E1 = float(np.sum(op.L @ f1 + op.dL(f0))) / mu
    return 2 * F0, E1 / F0


def periodic_tangent(q: float, r0: float, lam: float, spec: GridSpec,
                     time_spec: periodic.TimeSpec, rtol: float = 1e-12):
    """Discrete periodic (F0, A, diagnostics) by the P1 tangent of the periodic scheme."""
    g = spherical_grid(r0, q, spec)
    op = radial_operators(g, lam)
    mu, steps = g.mu, time_spec.steps()
    r0_vec = op.L @ np.ones(g.nr)
    g0, g0_mean, d0 = periodic.periodic_deficit(op.M, op.K, op.L, r0_vec, mu, steps, rtol=rtol)
    f0_pre = 1 - g0
    A1 = (op.K + (lam / 4) * sparse.diags(op.h)).tocsr()
    r1 = op.dL(f0_pre)
    g1, g1_mean, d1 = periodic.periodic_deficit(op.M, A1, op.L, r1, mu, steps, rtol=rtol)
    F0 = float(np.sum(op.L @ f0_pre)) / mu
    E1 = float(np.sum(r1 - op.L @ g1)) / mu
    return 2 * F0, E1 / F0, {"spherical": d0, "tangent": d1}


# ------------------------------------------------------------- finite epsilon

def p1_slope(result, eps):
    """(3/2) int profile x dx / eps for a 2D result."""
    # exact P1 projection of a piecewise-constant profile
    xf = result.x_faces
    moment = np.sum(result.profile * (xf[1:] ** 2 - xf[:-1] ** 2) / 2)
    return 1.5 * moment / eps


def finite_epsilon(q: float, r0: float, lam: float, spec: GridSpec, model: str = "sink",
                   eps=(0.01, 0.02), time_spec: periodic.TimeSpec | None = None):
    """eps^2-extrapolated P1 slope from paired 2D solves at +-eps (validation only).

    All solves use the radial faces of the spherical grid (``band = (0, 0)``), so the
    boundary stays in the same cut cell and the result is the discrete derivative of
    the 2D scheme. eps must keep R0(1 + eps x) inside that cell.
    """
    spec = replace(spec, band=(0.0, 0.0), offset=0.5)
    slopes = []
    for e in eps:
        pair = []
        for sgn in (1, -1):
            b = LossBoundary({"lc": lambda x, a=sgn * e: 1 + a * np.asarray(x, float)})
            g = Grid(b, r0, q, spec)
            if model == "sink":
                res = sink.solve(g, lam, "fv")
            else:
                res = periodic.solve(g, lam, time_spec or periodic.TimeSpec())
            pair.append(p1_slope(res, sgn * e))
        slopes.append(0.5 * (pair[0] + pair[1]))
    e1, e2 = eps
    return (e2**2 * slopes[0] - e1**2 * slopes[1]) / (e2**2 - e1**2), slopes
