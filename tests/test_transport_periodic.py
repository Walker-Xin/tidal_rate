"""Tests for transport.periodic and transport.dipole."""
from dataclasses import replace

import numpy as np
import pytest

from tidal_rate.transport import dipole, periodic, sink
from tidal_rate.transport.grid import Grid, GridSpec, LossBoundary

INF = float("inf")
R0 = 1e-5
BASE = GridSpec(c=0.4, ds_floor=0.02, growth=1.3, ds_max=1.0, pad=4, n_x=16, offset=0.3)
ISO = LossBoundary({"lc": lambda x: np.ones_like(np.asarray(x, float))})


def kinked(x):
    x = np.asarray(x, dtype=float)
    at = 1 - 0.4 * 0.3 + 0.15 * 0.09
    return np.where(x < 0.3, 1 - 0.4 * x + 0.15 * x**2, at - 0.9 * (x - 0.3))


NESTED = LossBoundary({"lc": lambda x: np.maximum(kinked(x), 0.8),
                       "cap": lambda x: np.full_like(np.asarray(x, float), 0.8)},
                      kinks=(0.3, 0.3 + (1 - 0.12 + 0.0135 - 0.8) / 0.9))


# ------------------------------------------------------------------ time grid

def test_time_spec():
    for spec in (periodic.TimeSpec(64, 0, 1), periodic.TimeSpec(64, 6, 2), periodic.TimeSpec(32, 4, 3)):
        st = spec.steps()
        assert st.sum() == pytest.approx(1.0, abs=1e-15) and np.all(st > 0)
        fine = spec.refined(1).steps()
        assert len(fine) == pytest.approx(2 * len(st), abs=2)
        assert spec.refined(1).coarsened(1).steps() == pytest.approx(spec.steps())
    assert np.allclose(periodic.TimeSpec(16, 0, 1).steps(), 1 / 16)
    graded = periodic.TimeSpec(16, 3, 2).steps()
    assert graded[0] == pytest.approx(1 / 16 / 8) and graded[2] == pytest.approx(1 / 16 / 4)


# ------------------------------------------------------- solver cross-checks

@pytest.mark.parametrize("lam", [0.0, 1.0, INF])
@pytest.mark.parametrize("cut_cell", ["linear", "constant"])
def test_gmres_matches_direct_cyclic(lam, cut_cell):
    g = Grid(NESTED, R0, 0.3, replace(BASE, cut_cell=cut_cell))
    ts = periodic.TimeSpec(8, 2, 1)
    a = periodic.solve(g, lam, ts)
    b = periodic.solve(g, lam, ts, direct=True)
    assert np.abs(a.f_pre - b.f_pre).max() < 1e-10
    for region in a.flux:
        assert np.allclose(a.flux[region], b.flux[region], rtol=1e-9, atol=1e-12)


@pytest.mark.parametrize("perturb", [1e-13, 1e-6])
def test_stalled_gmres_needs_small_true_residual(monkeypatch, perturb):
    g = Grid(NESTED, R0, 0.3, BASE)
    ts = periodic.TimeSpec(8, 2, 1)
    ref = periodic.solve(g, 1.0, ts)
    gmres = periodic.gmres

    def stalled(A, b, **kw):
        x, _ = gmres(A, b, **kw)
        return x * (1 + perturb), 20
    monkeypatch.setattr(periodic, "gmres", stalled)
    if perturb > 1e-9:
        with pytest.raises(RuntimeError, match="did not converge"):
            periodic.solve(g, 1.0, ts)
    else:
        r = periodic.solve(g, 1.0, ts)
        assert r.diagnostics["gmres_stalled_residual"] <= 1e-9
        assert np.abs(r.f_pre - ref.f_pre).max() < 1e-10


@pytest.mark.parametrize("lam", [0.0, 1.0, INF])
@pytest.mark.parametrize("q", [1e-2, 1.0, 1e2])
def test_identities(lam, q):
    g = Grid(NESTED, R0, q, BASE)
    r = periodic.solve(g, lam, periodic.TimeSpec(32, 0, 1))
    d = r.diagnostics
    assert d["periodic_residual"] < 1e-9
    assert d["aggregate_residual"] < 1e-8          # mu A <g> = L f_pre
    assert abs(d["supply_minus_loss_relative"]) < 1e-9
    assert d["gmres_iterations"] <= 20
    assert d["f_pre_min"] >= -1e-12 and d["f_post_min"] > -1e-3
    assert np.all(r.flux["cap"] <= r.flux["lc"] * (1 + 1e-12))


def test_first_order_in_phase_steps():
    g = Grid(NESTED, R0, 1.0, BASE)
    totals = [periodic.solve(g, 1.0, periodic.TimeSpec(n, 0, 1)).total for n in (16, 32, 64, 128)]
    d = np.abs(np.diff(totals))
    orders = np.log2(d[:-1] / d[1:])
    assert np.all(np.abs(orders - 1) < 0.1), orders


def test_graded_time_grid_converges_to_same_limit():
    g = Grid(NESTED, R0, 1.0, BASE)
    u = periodic.solve(g, 1.0, periodic.TimeSpec(512, 0, 1)).total
    gr = periodic.solve(g, 1.0, periodic.TimeSpec(512, 6, 4)).total
    assert gr == pytest.approx(u, rel=1e-4)


@pytest.mark.parametrize("q", [1e-6, 1e6])
def test_extreme_q_limits_approach_the_sink(q):
    g = Grid(ISO, 1e-6, q, BASE.refined(1))
    s = sink.solve(g, INF)
    p = periodic.solve(g, INF, periodic.TimeSpec(128, 0, 1))
    assert p.total / s.total == pytest.approx(1.0, abs=5e-4)


def test_lambda_large_tends_to_monopole():
    g = Grid(NESTED, R0, 0.3, BASE)
    ts = periodic.TimeSpec(16, 0, 1)
    limit = periodic.solve(g, INF, ts)
    gaps = [abs(periodic.solve(g, lam, ts).ratio / limit.ratio - 1) for lam in (1e2, 1e3, 1e4)]
    # angular modes decay within one orbit, so the gap reaches GMRES precision quickly
    assert gaps[0] < 1e-3 and gaps[0] > gaps[1] and max(gaps[1:]) < 1e-6


# -------------------------------------------------------------------- dipole

@pytest.mark.parametrize("lam", [0.0, 1.0, 4.0])
@pytest.mark.parametrize("q", [0.03, 1.0, 30.0])
def test_sink_tangent_converges_to_analytic(lam, q):
    F, A = dipole.sink_response(q, 1e-6, lam)
    errs = []
    for lev in (1, 2, 3):
        Ft, At = dipole.sink_tangent(q, 1e-6, lam, BASE.refined(lev))
        errs.append(abs(At / A - 1))
        assert Ft == pytest.approx(F, rel=1e-3)
    assert errs[-1] < 3e-4
    assert errs[-1] < errs[0]


def test_dipole_limits():
    assert dipole.sink_response(1e-6, 1e-6, 1.0)[1] == pytest.approx(0.5, abs=2e-3)
    assert round(dipole.sink_response(1e-6, 1e-6, 0.0)[1], 2) == 0.07
    assert dipole.sink_response(1e-6, 1e-6, 100.0)[1] == pytest.approx(5.0, rel=2e-3)   # sqrt(Lambda)/2
    for lam in (0.0, 1.0, 100.0):
        assert dipole.sink_response(1e6, 1e-6, lam)[1] == pytest.approx(1.0, abs=1e-3)  # full cone


@pytest.mark.parametrize("model", ["sink", "periodic"])
def test_tangent_matches_finite_epsilon(model):
    ts = periodic.TimeSpec(16, 0, 1)
    gaps = []
    for lev in (1, 2):
        spec = BASE.refined(lev)
        fe, _ = dipole.finite_epsilon(1.0, 1e-6, 1.0, spec, model=model, eps=(0.002, 0.004), time_spec=ts)
        if model == "sink":
            tan = dipole.sink_tangent(1.0, 1e-6, 1.0, spec)[1]
        else:
            tan = dipole.periodic_tangent(1.0, 1e-6, 1.0, spec, ts)[1]
        gaps.append(abs(fe / tan - 1))
    # the gap is the O(k^2) angular discretisation of P1 in the 2D solves
    assert gaps[1] < 1e-3 and gaps[1] < gaps[0] / 3


def test_periodic_tangent_diagnostics():
    F, A, d = dipole.periodic_tangent(1.0, 1e-6, 1.0, BASE.refined(1), periodic.TimeSpec(32, 0, 1))
    for part in ("spherical", "tangent"):
        assert d[part]["periodic_residual"] < 1e-9 and d[part]["aggregate_residual"] < 1e-8
    Fs, As = dipole.sink_response(1.0, 1e-6, 1.0)
    assert 0.9 < A / As < 1.1 and 0.9 < F / Fs < 1.1
