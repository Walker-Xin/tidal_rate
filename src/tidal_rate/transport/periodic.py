"""Periodic removal with deficit g = 1 - f and mu = q R0.

    reset:   M g_post = (M - L) g_pre + L 1
    orbit:   (M + dt mu A) g_next = M g
    balance: mu A <g> = L f_pre

Count events at pericentre and measure supply from the orbital mean.
The GMRES product uses the telescoping sum of phase steps to avoid
subtracting nearly equal exterior distributions.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, replace

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, gmres, splu, spsolve

from .grid import Grid
from .sink import INF, SinkResult


@dataclass(frozen=True)
class TimeSpec:
    """Phase steps per orbit: graded after the reset, then uniform.

    The base uniform step is H = 1/n. Level l (l = levels..1) contributes
    ``repeats`` steps of size H/2^l; the remaining time is split uniformly into
    steps close to H. ``levels = 0`` gives a uniform grid of n steps.
    """
    n: int = 256
    levels: int = 0
    repeats: int = 1

    def steps(self) -> np.ndarray:
        H = 1.0 / self.n
        graded = [H / 2**l for l in range(self.levels, 0, -1) for _ in range(self.repeats)]
        rest = 1.0 - sum(graded)
        n_rest = max(1, int(round(rest / H)))
        out = np.array(graded + [rest / n_rest] * n_rest)
        out[-1] += 1.0 - out.sum()           # exact unit period
        return out

    def refined(self, level: int = 1) -> "TimeSpec":
        """Every step halved `level` times (same grading)."""
        f = 2**level
        return replace(self, n=self.n * f, repeats=self.repeats * f)

    def coarsened(self, level: int = 1) -> "TimeSpec":
        f = 2**level
        if self.levels == 0:                 # uniform: repeats is unused
            if self.n % f:
                raise ValueError("n must be divisible by 2**level")
            return replace(self, n=self.n // f)
        if self.n % f or self.repeats % f:
            raise ValueError("n and repeats must be divisible by 2**level")
        return replace(self, n=self.n // f, repeats=self.repeats // f)


class Orbit:
    """Backward-Euler propagation over one orbit, with one factorisation per step size."""

    def __init__(self, M, A, mu, steps):
        self.M, self.A, self.mu, self.steps = M, A.tocsc(), mu, np.asarray(steps)
        Md = sparse.diags(M, format="csc")
        self.factors = {}
        for dt in np.unique(self.steps):
            self.factors[dt] = splu((Md + (dt * mu) * self.A).tocsc())
        self.evaluations = 0

    def run(self, Mw0):
        """Given M w_0, return (w_N, sum_n dtau_n w_n)."""
        w = self.factors[self.steps[0]].solve(Mw0)
        acc = self.steps[0] * w
        for dt in self.steps[1:]:
            w = self.factors[dt].solve(self.M * w)
            acc = acc + dt * w
        self.evaluations += 1
        return w, acc


def periodic_deficit(M, A, L, r, mu, steps, rtol=1e-11, maxiter=20, direct=False):
    """Solve the periodic problem for g_pre (see module docstring).

    M: mass vector; A, L: sparse matrices; r: reset source (mass units).
    Returns (g_pre, <g> over the orbit, diagnostics).
    """
    t0 = time.perf_counter()
    n = len(M)
    L = sparse.csr_matrix(L)
    orbit = Orbit(M, A, mu, steps)
    diag = {"unknowns": int(n), "phase_steps": int(len(steps)),
            "factorizations": len(orbit.factors), "gmres_iterations": 0}

    if direct:
        g_pre = _direct_cyclic(M, A, L, r, mu, steps)
    else:
        pre = splu((mu * A + L).tocsc())
        history = []

        def matvec(v):
            wN, acc = orbit.run(M * v - L @ v)
            return pre.solve(L @ v + mu * (A @ (v - wN + acc)))

        uN, _ = orbit.run(np.asarray(r, dtype=float))
        rhs = pre.solve(M * uN + mu * (A @ uN))
        g_pre, info = gmres(LinearOperator((n, n), matvec=matvec, dtype=float), rhs,
                            rtol=rtol, atol=0.0, restart=40, maxiter=maxiter,
                            callback=history.append, callback_type="pr_norm")
        if info != 0:
            # The true residual can stall above rtol at the accuracy of the orbit solves.
            res = np.linalg.norm(rhs - matvec(g_pre)) / np.linalg.norm(rhs)
            if not res <= 100 * rtol:
                raise RuntimeError(f"periodic GMRES did not converge (info={info}, residual={res:.1e})")
            diag["gmres_stalled_residual"] = float(res)
        diag["gmres_iterations"] = len(history)
    wN, acc = orbit.run(M * g_pre - L @ g_pre + r)
    scale = max(np.abs(g_pre).max(), 1e-300)
    aggregate = mu * (A @ acc) - (r - L @ g_pre)
    diag.update({
        "periodic_residual": float(np.abs(wN - g_pre).max() / scale),
        "aggregate_residual": float(np.abs(aggregate).max() / max(np.abs(r - L @ g_pre).max(), 1e-300)),
        "orbit_evaluations": orbit.evaluations,
        "seconds_core": time.perf_counter() - t0,
    })
    return g_pre, acc, diag


def _direct_cyclic(M, A, L, r, mu, steps):
    """Small-grid reference: the full block-cyclic space-phase system by sparse LU."""
    N, n = len(steps), len(M)
    Md = sparse.diags(M)
    blocks = [[None] * N for _ in range(N)]
    for k, dt in enumerate(steps):
        blocks[k][k] = Md + (dt * mu) * A
        if k > 0:
            blocks[k][k - 1] = -Md
    blocks[0][N - 1] = -(Md - L)
    big = sparse.bmat(blocks, format="csc")
    rhs = np.zeros(N * n)
    rhs[:n] = r
    return spsolve(big, rhs)[(N - 1) * n:]


# ---------------------------------------------------------------------------

@dataclass
class PeriodicResult(SinkResult):
    f_pre: np.ndarray | None = None
    f_mean: np.ndarray | None = None


def solve(grid: Grid, lam: float, time_spec: TimeSpec = TimeSpec(), rtol: float = 1e-11,
          direct: bool = False) -> PeriodicResult:
    """Periodic pericentre removal on ``grid`` with mixing scale Lambda (0 <= Lambda <= inf)."""
    lam = float(lam)
    if not lam >= 0:
        raise ValueError("Lambda must be >= 0 or infinity")
    t0 = time.perf_counter()
    nr, nx, mu = grid.nr, grid.nx, grid.mu
    steps = time_spec.steps()
    L2 = grid.loss_operator("lc", lam)
    if lam == INF:
        E = sparse.kron(sparse.identity(nr), np.ones((nx, 1)), format="csr")
        S = sparse.kron(sparse.identity(nr), np.ones((1, nx)), format="csr")
        M = 2.0 * grid.dR
        A = 2.0 * grid.K_R
        L = S @ L2 @ E
    else:
        M = np.kron(grid.dR, grid.k)
        A = (sparse.kron(grid.K_R, sparse.diags(grid.k))
             + lam * sparse.kron(sparse.diags(grid.h), grid.K_x)).tocsr()
        L = L2
    r = L @ np.ones(L.shape[1])
    g_pre, g_mean, diag = periodic_deficit(M, A, L, r, mu, steps, rtol=rtol, direct=direct)
    f_pre, f_mean = 1.0 - g_pre, 1.0 - g_mean
    full_pre = np.repeat(f_pre, nx) if lam == INF else f_pre
    full_mean = np.repeat(f_mean, nx) if lam == INF else f_mean
    flux = {reg: grid.flux(full_pre, reg, lam=lam) for reg in grid.moments}
    total = float(np.sum(grid.k * flux["lc"]))
    supply = grid.supply(full_mean)
    post = M * f_pre - L @ f_pre
    diag = {**grid.describe(), **diag}        # keep the solver's own unknown count (1D for Lambda = inf)
    diag.update({
        "supply_minus_loss_relative": (supply - total) / total,
        "f_pre_min": float(f_pre.min()), "f_post_min": float((post / M).min()),
        "seconds": time.perf_counter() - t0})
    shape = (nr,) if lam == INF else (nr, nx)
    return PeriodicResult(lam, "periodic", grid.x_faces, flux, total, None, diag,
                          f_pre=f_pre.reshape(shape), f_mean=f_mean.reshape(shape))
