"""Tests for transport.grid and transport.sink."""
import numpy as np
import pytest

from tidal_rate.transport import sink
from tidal_rate.transport.grid import Grid, GridSpec, LossBoundary, angular_faces

INF = float("inf")
R0 = 1e-5

ISOTROPIC = LossBoundary({"lc": lambda x: np.ones_like(x)})


def kinked_shape(x):
    """A curved boundary with a kink at x = 0.3 (unit-order variation, monotone pieces)."""
    x = np.asarray(x, dtype=float)
    left = 1 - 0.4 * x + 0.15 * x**2
    at = 1 - 0.4 * 0.3 + 0.15 * 0.09
    return np.where(x < 0.3, left, at - 0.9 * (x - 0.3))


KINKED = LossBoundary({"lc": kinked_shape}, kinks=(0.3,))


def island_shape(x):
    """Non-monotone: R_lc rises to an interior maximum, like the double-crossing island."""
    x = np.asarray(x, dtype=float)
    return 1.0 + 0.6 * np.exp(-((x - 0.5) / 0.25) ** 2) - 0.2 * x


ISLAND = LossBoundary({"lc": island_shape})

NESTED = LossBoundary({"lc": lambda x: np.maximum(kinked_shape(x), 0.8 * np.ones_like(x)),
                       "cap": lambda x: 0.8 * np.ones_like(np.asarray(x, float))},
                      kinks=(0.3, (1 - 0.8 - 0.12 + 0.0135) / 0.9 + 0.3))


BASE = GridSpec(c=0.2, growth=1.3, ds_max=1.0, pad=4, n_x=16)


# ----------------------------------------------------------------------- grid

def test_radial_faces():
    g = Grid(KINKED, R0, 0.01, BASE)
    assert g.s_faces[0] == pytest.approx(g.s_min) and g.s_faces[-1] == 0.0
    h = g.h
    assert np.all(h > 0)
    assert h.min() == pytest.approx(g.ds_min, rel=1e-12)
    assert g.ds_min == pytest.approx(0.2 * 0.1)
    ratio = np.maximum(h[1:] / h[:-1], h[:-1] / h[1:])
    assert np.all(ratio[2:-2] <= 1.3 * (1 + 1e-12))   # the end cells may absorb a remainder
    assert np.all(ratio <= 2.0)
    band = np.log(R0 * kinked_shape(np.linspace(-1, 1, 201)))
    inside = (g.s > band.min()) & (g.s < band.max())
    assert np.allclose(h[inside], g.ds_min)
    uniform = Grid(KINKED, R0, 1.0, GridSpec(c=0.1, growth=1.0, ds_max=0.1, n_x=8))
    assert np.allclose(uniform.h[1:-2], 0.1) and np.all(np.abs(uniform.h / 0.1 - 1) < 0.5)


def test_angular_faces_hold_kinks_and_equator():
    faces = angular_faces(20, (0.3, -0.71))
    for p in (-1.0, -0.71, 0.0, 0.3, 1.0):
        assert np.any(faces == p)
    assert np.all(np.diff(faces) > 0)
    g = Grid(KINKED, R0, 1.0, BASE)
    assert 0.3 in g.x_faces and 0.0 in g.x_faces


def test_refined_spec_halves_cells():
    g0, g1 = Grid(KINKED, R0, 1.0, BASE), Grid(KINKED, R0, 1.0, BASE.refined(1))
    assert g1.nx == 2 * g0.nx
    assert np.array_equal(g1.x_faces[::2], g0.x_faces)          # nested angular cells
    assert g1.ds_min == pytest.approx(g0.ds_min / 2)
    assert 1.8 < g1.nr / g0.nr < 2.2


def test_moments_integrate_the_region():
    g = Grid(KINKED, R0, 0.1, BASE)
    m = g.moments["lc"]
    exact = np.sum(g.w_nodes * (R0 * kinked_shape(g.x_nodes) - g.R_faces[0]), axis=1)
    assert np.allclose(m.w0.sum(axis=0), exact, rtol=1e-12)
    assert np.all(m.w0 >= 0) and np.all(m.w0 <= g.dR[:, None] * g.k[None, :] * (1 + 1e-12))
    iso = Grid(ISOTROPIC, R0, 0.1, BASE)
    assert np.abs(iso.moments["lc"].wx).max() < 1e-12 * np.abs(iso.moments["lc"].w0).max()


# --------------------------------------------------------------- conservation

@pytest.mark.parametrize("cut_cell", ["linear", "constant"])
@pytest.mark.parametrize("lam", [0.0, 1.0, 10.0])
def test_supply_equals_loss(cut_cell, lam):
    from dataclasses import replace
    g = Grid(NESTED, R0, 0.05, replace(BASE, cut_cell=cut_cell))
    r = sink.solve(g, lam, "fv")
    assert abs(r.diagnostics["supply_minus_loss_relative"]) < 1e-11
    assert r.diagnostics["f_min"] >= 0
    assert np.all(r.flux["cap"] <= r.flux["lc"] * (1 + 1e-12))
    assert r.total == pytest.approx(sum(r.hemispheres()), rel=1e-14)


# ------------------------------------------------------- analytic references

@pytest.mark.parametrize("q", [0.03, 1.0, 30.0])
def test_isotropic_exact_routes(q):
    exact = 2 * sink.slice_flux(R0, q * R0)
    g = Grid(ISOTROPIC, R0, q, BASE)
    assert sink.solve(g, 0.0).total == pytest.approx(exact, rel=1e-13)
    assert sink.solve(g, INF).total == pytest.approx(exact, rel=1e-12)


@pytest.mark.parametrize("q", [0.03, 1.0, 30.0])
@pytest.mark.parametrize("lam", [0.0, 1.0, 30.0, INF])
def test_isotropic_fv_second_order(q, lam):
    """Isotropic boundary: total = 2 F_slice for every Lambda. Off-face boundary (cut cells)."""
    from dataclasses import replace
    exact = 2 * sink.slice_flux(R0, q * R0)
    spec = replace(BASE, n_x=4, offset=0.37)
    errs = [abs(sink.solve(Grid(ISOTROPIC, R0, q, spec.refined(l)), lam, "fv").total / exact - 1)
            for l in (1, 2, 3)]
    assert errs[-1] < 2e-5
    assert np.log2(errs[1] / errs[2]) > 1.7


@pytest.mark.parametrize("q", [1e-2, 1.0])
@pytest.mark.parametrize("cut_cell", ["linear", "constant"])
def test_lambda0_fv_matches_exact_slices(q, cut_cell):
    """Lambda = 0 2D finite volumes vs exact slices, curved kinked boundary: second order."""
    from dataclasses import replace
    spec = replace(BASE, cut_cell=cut_cell, offset=0.21)
    errs = []
    for l in (1, 2, 3):
        g = Grid(KINKED, R0, q, spec.refined(l))
        exact, num = sink.solve(g, 0.0), sink.solve(g, 0.0, "fv")
        errs.append(np.abs(num.profile - exact.profile).max())
    assert errs[-1] < 2e-4
    assert np.log2(errs[1] / errs[2]) > 1.7


def test_lambda0_partition_matches_fv():
    g = Grid(NESTED, R0, 0.1, BASE.refined(3))
    exact, num = sink.solve(g, 0.0), sink.solve(g, 0.0, "fv")
    for region in ("lc", "cap"):
        assert np.allclose(num.flux[region], exact.flux[region], rtol=2e-4, atol=2e-4 * exact.flux["lc"].max())


# ----------------------------------------------------------------------- MMS

def _mms_rhs(g, lam):
    """Manufactured f* = 1 + phi(s) A(x) and the cell integrals of its residual Q."""
    sm, sc, w, alpha, beta = g.s_min, np.log(g.r0) + 0.2, 0.5, -0.5, 0.3
    t0 = np.tanh(-sc / w)

    def phi(s): return alpha * ((s - sm) ** 2 - sm**2) / sm**2 + beta * (np.tanh((s - sc) / w) - t0)
    def dphi(s): return 2 * alpha * (s - sm) / sm**2 + beta / w / np.cosh((s - sc) / w) ** 2
    def iphi(s):
        lc = np.logaddexp((s - sc) / w, -(s - sc) / w) - np.log(2)
        return alpha * ((s - sm) ** 3 / 3 - sm**2 * s) / sm**2 + beta * (w * lc - t0 * s)
    def A(x): return 1 + 0.5 * x + 0.3 * x**2
    def iA(x): return x + 0.25 * x**2 + 0.1 * x**3
    def flux_x(x): return (1 - x**2) * (0.5 + 0.6 * x) / 8

    sf, xf = g.s_faces, g.x_faces
    D = np.outer(np.diff(dphi(sf)), np.diff(iA(xf)))
    X = np.outer(np.diff(iphi(sf)), np.diff(flux_x(xf)))
    # sink part: (1/mu) int dx int_{s-}^{min(s+, s_b)} e^s f* ds, Gauss in x and s
    xn, xw = np.polynomial.legendre.leggauss(24)
    sn, sw = np.polynomial.legendre.leggauss(20)
    xs = g.x[:, None] + 0.5 * g.k[:, None] * xn                      # (nx, 24)
    wx = 0.5 * g.k[:, None] * xw
    sb = np.log(g.r0 * g.boundary.regions["lc"](xs))
    lo = sf[:-1, None, None]
    top = np.clip(sb[None], lo, sf[1:, None, None])                 # (nr, nx, 24)
    half = 0.5 * (top - lo)
    ss = lo[..., None] + half[..., None] * (1 + sn)                 # (nr, nx, 24, 20)
    inner = np.sum(sw * np.exp(ss) * (1 + phi(ss) * A(xs)[None, :, :, None]), axis=-1) * half
    Sig = np.sum(wx[None] * inner, axis=-1) / g.mu
    Q = D + lam * X - Sig
    f_star = 1 + np.outer(phi(g.s), A(g.x))
    return Q, Sig, f_star


@pytest.mark.parametrize("cut_cell", ["linear", "constant"])
def test_mms_curved_kinked_boundary(cut_cell):
    """Observed order in (s, x) for a manufactured solution with a curved, kinked sink edge."""
    from dataclasses import replace
    lam, q = 1.0, 0.3
    spec = replace(BASE, cut_cell=cut_cell, offset=0.29)
    errs_f, errs_flux = [], []
    for l in (0, 1, 2):
        g = Grid(KINKED, 1e-3, q, spec.refined(l))
        A, rhs = g.matrix(lam)
        Q, Sig, f_star = _mms_rhs(g, lam)
        f = sink.splu(A).solve(rhs - Q.ravel()).reshape(g.nr, g.nx)
        errs_f.append(np.abs(f - f_star).max())
        exact_flux = Sig.sum(axis=0) / g.k
        errs_flux.append(np.abs(g.flux(f) - exact_flux).max() / exact_flux.max())
    order_f = np.log2(errs_f[1] / errs_f[2])
    order_flux = np.log2(errs_flux[1] / errs_flux[2])
    # second order for the linear scheme; the constant scheme measures ~1.8 here
    need = 1.8 if cut_cell == "linear" else 1.6
    assert order_f > need and order_flux > need, (errs_f, errs_flux)


# ------------------------------------------------------- Lambda -> infinity

@pytest.mark.parametrize("boundary", [KINKED, ISLAND], ids=["kinked", "island"])
def test_theta_matches_brute_force(boundary):
    mono = sink.MonotoneBoundary(boundary.regions["lc"], boundary.kinks)
    x = np.linspace(-1, 1, 400001)
    u_lc = np.log(boundary.regions["lc"](x))
    u = np.linspace(u_lc.min() - 0.01, u_lc.max() + 0.01, 57)
    brute = np.array([0.5 * 2 * np.mean(u_lc > v) for v in u])
    assert np.abs(mono.theta(u) - brute).max() < 2e-5


@pytest.mark.parametrize("boundary", [KINKED, ISLAND, NESTED], ids=["kinked", "island", "nested"])
@pytest.mark.parametrize("q", [1e-2, 1.0])
def test_monopole_ode_matches_fine_fv(boundary, q):
    """ODE vs 1D finite volumes extrapolated to zero spacing, < 1e-6."""
    spec = GridSpec(c=0.05, growth=1.1, ds_max=0.25, pad=8, n_x=32, offset=0.3)
    ode = sink.solve(Grid(boundary, R0, q, spec), INF)
    assert abs(ode.diagnostics["supply_minus_loss_relative"]) < 1e-9
    from dataclasses import replace
    fv = [sink.solve(Grid(boundary, R0, q, replace(spec.refined(l), x_refine=1)), INF, "fv")
          for l in (2, 3)]
    for region in ode.flux:
        rich = (4 * fv[1].flux[region] - fv[0].flux[region]) / 3
        assert np.abs(rich / ode.flux[region] - 1).max() < 1e-6
    rich_total = (4 * fv[1].total - fv[0].total) / 3
    assert rich_total == pytest.approx(ode.total, rel=1e-7)


def test_large_lambda_tends_to_monopole():
    g = Grid(KINKED, R0, 0.3, BASE.refined(1))
    limit = sink.solve(g, INF, "fv")
    gaps = [abs(sink.solve(g, lam, "fv").ratio / limit.ratio - 1) for lam in (1e2, 1e3, 1e4)]
    assert gaps[0] > gaps[1] > gaps[2]
    assert 5 < gaps[0] / gaps[1] < 15 and gaps[2] < 1e-3


# ---------------------------------------------------------------- R_min

@pytest.mark.parametrize("q", [1e-2, 1.0, 1e2])
def test_inner_cutoff_reduction(q):
    from dataclasses import replace
    a = sink.solve(Grid(KINKED, R0, q, BASE), 1.0, "fv")
    b = sink.solve(Grid(KINKED, R0, q, replace(BASE, rmin_factor=1e-10)), 1.0, "fv")
    # a reflecting cutoff drops (1/mu) int_0^Rmin f dR ~ rmin_factor R0 f / mu per unit x
    bound = 2 * 1e-7 * R0 / (q * R0) / a.total
    assert abs(b.total / a.total - 1) < max(bound, 1e-12)
    assert np.abs(b.profile - a.profile).max() < max(bound, 1e-12)


def test_positivity_small_q_linear_cut_cells():
    g = Grid(KINKED, R0, 1e-4, BASE)
    r = sink.solve(g, 1.0, "fv")
    assert r.diagnostics["f_min"] >= 0
    assert abs(r.diagnostics["supply_minus_loss_relative"]) < 1e-10
