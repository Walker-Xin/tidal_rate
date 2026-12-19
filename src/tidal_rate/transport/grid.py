"""Finite volumes in s = ln R and x = L_z/L, with mu = q R0.

    f_ss + (Lambda/8) d_x[(1-x²) f_x] = (R/mu) Theta(R_lc - R) f

The loss measure is dR dx. Using the same cut-cell moments for removal
and counting enforces conservation. Below the grid scale the boundary
layer (width ~sqrt(q) in s) is unresolved and accuracy drops to first order.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable, Mapping

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import sparse


@dataclass(frozen=True)
class LossBoundary:
    """Shapes R_b(x)/R0 of nested loss regions R < R_b(x).

    ``regions`` maps names to vectorised shape functions. ``"lc"`` is the
    outermost region and the only one that removes stars; the others (e.g.
    ``"cap"``) only partition the events. ``kinks`` lists interior x where any
    shape is not smooth.
    """
    regions: Mapping[str, Callable[[np.ndarray], np.ndarray]]
    kinks: tuple[float, ...] = ()

    def __post_init__(self):
        if "lc" not in self.regions:
            raise ValueError("LossBoundary needs an 'lc' region")
        if any(not -1 < k < 1 for k in self.kinks):
            raise ValueError("kinks must be interior points of (-1, 1)")


@dataclass(frozen=True)
class GridSpec:
    """Grid parameters. Production values are set in configs/grid_rules.toml."""
    c: float = 0.05               # ds_min = max(c * min(1, sqrt(q)), ds_floor) in the boundary band
    ds_floor: float = 0.0         # smallest ds_min (empty-cone regime)
    growth: float = 1.15          # max ratio of neighbouring radial widths outside the band
    ds_max: float = 0.5           # largest radial width
    pad: int = 4                  # extra fine cells on each side of the band
    n_x: int = 64                 # target number of angular cells at refinement level 0
    x_refine: int = 1             # each level-0 angular cell is split into this many
    rmin_factor: float = 1e-7     # R_min = R0 * rmin_factor
    quad: int = 16                # Gauss nodes per angular cell for moments
    cut_cell: str = "linear"      # "linear" or "constant" (first order)
    offset: float = 0.0           # shift of the band faces, in units of ds_min
    band: tuple | None = None     # fix the band to (lo, hi) in ln(R/R0) instead of the shapes' range
                                  # (validation only: lets nearby boundaries share radial faces)

    def coarsened(self, level: int = 1) -> "GridSpec":
        """Inverse of ``refined``: every cell doubled ``level`` times."""
        f = 2 ** level
        if self.pad % f or self.x_refine % f:
            raise ValueError("pad and x_refine must be divisible by 2**level to coarsen")
        return replace(self, c=self.c * f, ds_floor=self.ds_floor * f,
                       growth=self.growth ** f, ds_max=self.ds_max * f,
                       pad=self.pad // f, x_refine=self.x_refine // f)

    def refined(self, level: int = 1) -> "GridSpec":
        """The grid with every cell halved `level` times (geometric runs: growth -> sqrt(growth))."""
        f = 2 ** level
        return replace(self, c=self.c / f, ds_floor=self.ds_floor / f,
                       growth=self.growth ** (1 / f), ds_max=self.ds_max / f,
                       pad=self.pad * f, x_refine=self.x_refine * f)


@dataclass
class Moments:
    w0: np.ndarray                # (nr, nx)
    ws: np.ndarray
    wx: np.ndarray
    cut: np.ndarray               # bool (nr, nx): partially covered cells


def radial_faces(s_lo: float, s_hi: float, s_min: float, ds_min: float, spec: GridSpec):
    """Faces from s_min to 0: uniform ds_min on [s_lo, s_hi] (+pad), geometric outside."""
    lo = s_lo - (spec.pad + spec.offset) * ds_min
    n_band = max(1, int(np.ceil((s_hi - s_lo) / ds_min)) + 2 * spec.pad)
    band = lo + ds_min * np.arange(n_band + 1)
    if band[0] <= s_min or band[-1] >= 0:
        raise ValueError("boundary band reaches the domain edge; check R0, rmin_factor and shapes")

    def grow(start, stop, sign):
        """Geometric widths from `start` towards `stop`. The farthest cell absorbs the
        remainder (merged into its neighbour if under half a cell), so the cells near
        the band do not depend on where the run ends."""
        distance, widths, width = abs(stop - start), [], ds_min
        while sum(widths) < distance:
            width = min(width * spec.growth, spec.ds_max)
            widths.append(width)
        widths[-1] = distance - sum(widths[:-1])
        if len(widths) > 1 and widths[-1] < 0.5 * widths[-2]:
            widths[-2] += widths.pop()
        faces = start + sign * np.r_[0.0, np.cumsum(widths)]
        faces[-1] = stop
        return faces

    up = grow(band[-1], 0.0, +1)
    down = grow(band[0], s_min, -1)[::-1]
    faces = np.r_[down[:-1], band, up[1:]]
    if np.any(np.diff(faces) <= 0):
        raise ValueError("non-increasing radial faces")
    return faces


def angular_faces(n_x: int, kinks=(), refine: int = 1):
    """Faces on [-1, 1] containing -1, 0, +1 and every kink, uniform within segments.

    Segment counts are fixed at level 0 and multiplied by ``refine``, so refined
    grids nest exactly in the coarse ones.
    """
    points = np.unique(np.r_[-1.0, 0.0, 1.0, np.asarray(kinks, dtype=float)])
    lengths = np.diff(points)
    counts = refine * np.maximum(1, np.round(n_x * lengths / 2).astype(int))
    faces = [points[0]]
    for a, b, n in zip(points[:-1], points[1:], counts):
        faces.extend(np.linspace(a, b, n + 1)[1:])
    faces = np.array(faces)
    faces[[0, -1]] = -1.0, 1.0
    return faces


def cell_counts(boundary: LossBoundary, r0: float, q: float, spec: GridSpec) -> tuple[int, int]:
    """(nr, nx) of the Grid that ``Grid(boundary, r0, q, spec)`` would build, without its operators."""
    x_faces = angular_faces(spec.n_x, boundary.kinks, spec.x_refine)
    k = np.diff(x_faces)
    nodes, _ = leggauss(spec.quad)
    xn = 0.5 * (x_faces[:-1] + x_faces[1:])[:, None] + 0.5 * k[:, None] * nodes
    vals = np.concatenate([np.ravel(fn(xn)) for fn in boundary.regions.values()])
    lo, hi = (np.log(r0 * vals.min()), np.log(r0 * vals.max())) if spec.band is None else \
        (np.log(r0) + spec.band[0], np.log(r0) + spec.band[1])
    ds_min = max(spec.c * min(1.0, np.sqrt(q)), spec.ds_floor)
    s_faces = radial_faces(lo, hi, np.log(r0 * spec.rmin_factor), ds_min, spec)
    return len(s_faces) - 1, len(x_faces) - 1


class Grid:
    """A finite-volume system for one boundary, R0 and q (see module docstring)."""

    def __init__(self, boundary: LossBoundary, r0: float, q: float, spec: GridSpec = GridSpec()):
        if not (0 < r0 < 1 and 0 < q < np.inf):
            raise ValueError("need 0 < R0 < 1 and finite q > 0")
        if spec.cut_cell not in ("linear", "constant"):
            raise ValueError("cut_cell must be 'linear' or 'constant'")
        self.boundary, self.r0, self.q, self.spec = boundary, r0, q, spec
        self.mu = q * r0

        # angular cells and quadrature nodes
        self.x_faces = angular_faces(spec.n_x, boundary.kinks, spec.x_refine)
        self.k = np.diff(self.x_faces)
        self.x = 0.5 * (self.x_faces[:-1] + self.x_faces[1:])
        nodes, weights = leggauss(spec.quad)
        self.x_nodes = self.x[:, None] + 0.5 * self.k[:, None] * nodes      # (nx, quad)
        self.w_nodes = 0.5 * self.k[:, None] * weights                      # integrates dx
        self.shapes = {name: np.asarray(fn(self.x_nodes), dtype=float)
                       for name, fn in boundary.regions.items()}
        for name, v in self.shapes.items():
            if not np.all(np.isfinite(v) & (v > 0)):
                raise ValueError(f"shape {name!r} must be finite and positive")

        # radial cells
        all_b = np.log(r0) + np.log(np.concatenate([v.ravel() for v in self.shapes.values()]))
        self.ds_min = max(spec.c * min(1.0, np.sqrt(q)), spec.ds_floor)
        self.s_min = np.log(r0 * spec.rmin_factor)
        lo_b, hi_b = (all_b.min(), all_b.max()) if spec.band is None else \
            (np.log(r0) + spec.band[0], np.log(r0) + spec.band[1])
        self.s_faces = radial_faces(lo_b, hi_b, self.s_min, self.ds_min, spec)
        self.h = np.diff(self.s_faces)
        self.s = 0.5 * (self.s_faces[:-1] + self.s_faces[1:])
        self.R_faces = np.exp(self.s_faces)
        self.dR = np.diff(self.R_faces)

        self.moments = {name: self._moments(v) for name, v in self.shapes.items()}
        self.K_R, self.source = self._radial_operator()
        self.K_x = self._angular_operator()

    # ------------------------------------------------------------------ sizes
    @property
    def nr(self): return len(self.h)

    @property
    def nx(self): return len(self.k)

    # ---------------------------------------------------------------- moments
    def _moments(self, shape):
        nr, nx = self.nr, self.nx
        sb = np.log(self.r0 * shape)                                         # (nx, quad)
        w0 = np.zeros((nr, nx)); ws = np.zeros((nr, nx)); wx = np.zeros((nr, nx))
        lo, hi = self.s_faces[:-1], self.s_faces[1:]
        full = hi <= sb.min()
        w0[full] = self.dR[full, None] * self.k[None, :]
        ws[full] = (_first_moment(lo, hi, self.s)[full, None]) * self.k[None, :]
        band = np.flatnonzero((hi > sb.min()) & (lo < sb.max()))
        if band.size:
            top = np.clip(sb[None, :, :], lo[band, None, None], hi[band, None, None])
            d_r = np.exp(top) - np.exp(lo[band, None, None])
            m1 = _first_moment(lo[band, None, None], top, self.s[band, None, None])
            dx_nodes = self.x_nodes - self.x[:, None]
            w0[band] = np.sum(self.w_nodes * d_r, axis=-1)
            ws[band] = np.sum(self.w_nodes * m1, axis=-1)
            wx[band] = np.sum(self.w_nodes * dx_nodes * d_r, axis=-1)
        full_w0 = self.dR[:, None] * self.k[None, :]
        cut = (w0 > 0) & (w0 < full_w0 * (1 - 1e-14))
        return Moments(w0, ws, wx, cut)

    # -------------------------------------------------------------- operators
    def _radial_operator(self):
        cond = 1.0 / np.diff(self.s)
        outer = 2.0 / self.h[-1]
        diag = np.r_[0.0, cond] + np.r_[cond, outer]
        K = sparse.diags([-cond, diag, -cond], [-1, 0, 1], format="csr")
        b = np.zeros(self.nr)
        b[-1] = outer
        return K, b

    def _angular_operator(self):
        a = (1 - self.x_faces[1:-1] ** 2) / 8 / np.diff(self.x)
        diag = np.r_[0.0, a] + np.r_[a, 0.0]
        return sparse.diags([-a, diag, -a], [-1, 0, 1], format="csr")

    def _gradients(self):
        """Sparse maps f -> g_s and f -> g_x per cell (flattened i * nx + j)."""
        nr, nx = self.nr, self.nx
        # radial: central differences, one-sided at the domain edges
        rows = np.arange(nr)
        lo = np.maximum(rows - 1, 0)
        hi = np.minimum(rows + 1, nr - 1)
        d = self.s[hi] - self.s[lo]
        Gs1 = sparse.csr_matrix((np.r_[1 / d, -1 / d], (np.r_[rows, rows], np.r_[hi, lo])),
                                shape=(nr, nr))
        # angular: one-sided at poles and next to kink faces
        kink_face = np.isin(self.x_faces, self.boundary.kinks)
        left_ok = ~kink_face[:-1]; left_ok[0] = False      # face j-1/2 usable
        right_ok = ~kink_face[1:]; right_ok[-1] = False    # face j+1/2 usable
        jl = np.where(left_ok, np.arange(nx) - 1, np.arange(nx))
        jr = np.where(right_ok, np.arange(nx) + 1, np.arange(nx))
        dx = self.x[jr] - self.x[jl]
        safe = dx > 0
        vals = np.where(safe, 1 / np.where(safe, dx, 1), 0.0)
        Gx1 = sparse.csr_matrix((np.r_[vals, -vals], (np.r_[np.arange(nx), np.arange(nx)], np.r_[jr, jl])),
                                shape=(nx, nx))
        self._neighbours = (lo, hi, jl, jr)
        return (sparse.kron(Gs1, sparse.identity(nx), format="csr"),
                sparse.kron(sparse.identity(nr), Gx1, format="csr"))

    def _limiters(self, m: Moments, lam: float):
        """Scale factors (<= 1) on the gradient terms that keep the matrix an M-matrix.

        The gradient terms put +|W|/(mu d) on one neighbour; it must not exceed that
        neighbour's (negative) diffusive coupling. Inactive when ds_min << sqrt(q).
        """
        lo, hi, jl, jr = self._neighbours
        rows, cols = np.arange(self.nr), np.arange(self.nx)
        # radial couplings k_j c_{i+-1/2}
        c = 1.0 / np.diff(self.s)
        c_up = np.r_[c, 0.0][:, None] * self.k[None, :]
        c_dn = np.r_[0.0, c][:, None] * self.k[None, :]
        d_s = (self.s[hi] - self.s[lo])[:, None]
        coef = np.abs(m.ws) / (self.mu * d_s)
        bound = np.where(m.ws > 0, c_up, c_dn)
        alpha_s = np.where(coef > bound, bound / np.where(coef > 0, coef, 1.0), 1.0)
        # angular couplings Lambda h_i (1 - x_f^2)/8 / (x_{j+1} - x_j)
        a = np.r_[(1 - self.x_faces[1:-1] ** 2) / 8 / np.diff(self.x), 0.0]   # face j+1/2
        a_right = np.where(jr != cols, a, 0.0)
        a_left = np.where(jl != cols, np.r_[0.0, a[:-1]], 0.0)
        d_x = np.where(jr != jl, self.x[jr] - self.x[jl], 1.0)[None, :]
        coef = np.abs(m.wx) / (self.mu * d_x)
        if np.isinf(lam):
            alpha_x = np.ones_like(coef)
        else:
            bound = lam * self.h[:, None] * np.where(m.wx > 0, a_right, a_left)[None, :]
            alpha_x = np.where(coef > bound, bound / np.where(coef > 0, coef, 1.0), 1.0)
        return alpha_s, alpha_x

    def loss_operator(self, region: str = "lc", lam: float = 1.0):
        """Sparse map f -> mu * (cell event integral) for a region; also the sink for 'lc'.

        ``lam`` enters only through the M-matrix limiter of the linear cut-cell terms,
        so the same operator must be used in the matrix and in the fluxes.
        """
        m = self.moments[region]
        W = sparse.diags(m.w0.ravel())
        if self.spec.cut_cell == "linear":
            Gs, Gx = self._gradients()
            alpha_s, alpha_x = self._limiters(m, lam)
            ws = np.where(m.cut, alpha_s * m.ws, 0.0).ravel()
            wx = np.where(m.cut, alpha_x * m.wx, 0.0).ravel()
            W = W + sparse.diags(ws) @ Gs + sparse.diags(wx) @ Gx
        return W.tocsr()

    def matrix(self, lam: float):
        """System matrix and right-hand side for finite Lambda (flattened i * nx + j)."""
        Ik = sparse.diags(self.k)
        A = (sparse.kron(self.K_R, Ik) + lam * sparse.kron(sparse.diags(self.h), self.K_x)
             + self.loss_operator("lc", lam) / self.mu)
        rhs = np.kron(self.source, self.k)
        return A.tocsc(), rhs

    # ------------------------------------------------------------- diagnostics
    def flux(self, f, region: str = "lc", loss=None, lam: float = 1.0):
        """Cell-averaged dF/dx in each angular cell for region R < R_region(x)."""
        loss = self.loss_operator(region, lam) if loss is None else loss
        events = (loss @ np.ravel(f)).reshape(self.nr, self.nx).sum(axis=0) / self.mu
        return events / self.k

    def supply(self, f):
        """Flux through s = 0: int (2/h_N)(1 - f_N) dx."""
        f = np.reshape(f, (self.nr, self.nx))
        return float(np.sum(self.k * (2.0 / self.h[-1]) * (1.0 - f[-1])))

    def hemispheres(self, dfdx):
        """(F-, F+): integrals of a per-cell flux over x < 0 and x > 0."""
        neg = self.x < 0
        return float(np.sum((self.k * dfdx)[neg])), float(np.sum((self.k * dfdx)[~neg]))

    def describe(self):
        return {"nr": self.nr, "nx": self.nx, "unknowns": self.nr * self.nx,
                "ds_min": self.ds_min, "s_min": self.s_min,
                "cut_cells": int(self.moments["lc"].cut.sum())}


def _first_moment(a, b, c):
    """int_a^b (s - c) e^s ds."""
    return (b - c - 1) * np.exp(b) - (a - c - 1) * np.exp(a)
