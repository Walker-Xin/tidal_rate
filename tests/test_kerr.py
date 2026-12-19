"""Tests for tidal_rate.kerr: tensor reader, orbits, boundaries and Hills thresholds.

Reference data:
- tests/fixtures/wolfram/lcap_vs_chi.json, ltdesol_vs_chi.json: the Wolfram implementation
  at commit f23901f (chisolplusL at WorkingPrecision 32; Ltdesol).
- tests/fixtures/wolfram/ltde_a099_x201.json: Wolfram L_tde tables at 1e7 and 8e7 M_sun
  with recorded critical tides, and the 8e7 crossing point (Fig. 1).
"""
import ast
import json
from pathlib import Path

import numpy as np
import pytest

from tidal_rate.constants import SOLAR_STAR, Star
from tidal_rate.kerr import boundaries as kb
from tidal_rate.kerr import orbits
from tidal_rate.kerr.tensor import (FUNCTIONS, TENSOR_PATH, TENSOR_SHA256, VARIABLES,
                                    TidalTensor, default_tensor, parse)

FIXTURES = Path(__file__).parent / "fixtures"


def load(name):
    return json.loads((FIXTURES / name).read_text())


def turning_points():
    """A spread of (a, x, L, r) turning points outside the capture radius."""
    out = []
    for a in (0.0, 0.3, 0.75, 0.99):
        for x in (-1.0, -0.6, 0.0, 0.45, 0.9, 1.0):
            r_cap, _ = orbits.capture(a, x)
            for f in (1.0, 1.05, 1.7, 4.0):
                r = r_cap * f
                out.append((a, x, orbits.turning_point_l(a, x, r), r))
    return out


# --------------------------------------------------------------------- tensor

def test_tensor_hash_matches_readme():
    assert default_tensor().sha256 == TENSOR_SHA256
    readme = (Path(__file__).parents[1] / "README.md").read_text()
    assert TENSOR_SHA256 in readme


def test_tensor_refuses_wrong_hash():
    with pytest.raises(ValueError, match="SHA-256"):
        TidalTensor(TENSOR_PATH, expected_sha256="0" * 64)


OK_ROW = "{0, 0, 0, 0}"


@pytest.mark.parametrize("bad", [
    "Cloc = {{1}}",                                                    # wrong assignment
    "ClocHalt = {{1, 2}, {3, 4}}",                                     # wrong shape
    "ClocHalt = {" + ", ".join([OK_ROW] * 3) + "}",                     # 3 rows
    "ClocHalt = {{Exp[r], 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",  # unknown function
    "ClocHalt = {{q, 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",       # unknown symbol
    "ClocHalt = {{Sin[r, a], 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",
    "ClocHalt = {{Get[\"x\"], 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",
    "ClocHalt = {{x = 1, 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",
    "ClocHalt = {{r.a, 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",
    "ClocHalt = {{__import__, 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",
    "ClocHalt = {{(r, 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",       # unbalanced
    "ClocHalt = {{Sin[r}, 0, 0, 0}, " + ", ".join([OK_ROW] * 3) + "}",   # mismatched
])
def test_parse_refuses_unexpected_grammar(bad):
    with pytest.raises(ValueError):
        parse(bad)


def test_parse_accepts_minimal_table():
    tree = parse("ClocHalt = {" + ", ".join(["{Sin[r]^2, -a, Sqrt[dt], 1.5}"] * 4) + "};")
    assert isinstance(tree.body, ast.List)


def test_cse_matches_direct_evaluation():
    """The common-subexpression compiler reproduces a plain evaluation of the table."""
    tree = parse(TENSOR_PATH.read_text())
    rows = [[compile(ast.Expression(e), "direct", "eval") for e in row.elts[1:]]
            for row in tree.body.elts[1:]]
    tensor = default_tensor()
    for a, x, ell, r in turning_points()[::7]:
        v = orbits.equatorial_velocity(a, x, ell, r)
        env = dict(FUNCTIONS, **dict(zip(VARIABLES, (a, r, orbits.EQUATOR, *map(float, v)))))
        direct = np.array([[eval(c, {}, env) for c in row] for row in rows], dtype=float)
        fast = tensor.spatial(a, r, orbits.EQUATOR, *v)
        assert np.allclose(fast, direct, rtol=1e-13, atol=1e-13 * np.abs(direct).max())


def test_spatial_block_symmetric_and_traceless():
    tensor = default_tensor()
    for a, x, ell, r in turning_points():
        m = tensor.spatial(a, r, orbits.EQUATOR, *orbits.equatorial_velocity(a, x, ell, r))
        scale = np.abs(m).max()
        assert np.abs(m - m.T).max() <= 1e-12 * scale
        assert abs(np.trace(m)) <= 1e-12 * scale  # vacuum: the tidal tensor is trace-free


def test_schwarzschild_eigenvalues():
    """Marck (1983): eigenvalues (1/r^3){-2-3u, 1, 1+3u}, u = L^2/r^2, at any turning point."""
    tensor = default_tensor()
    for a, x, ell, r in turning_points():
        if a != 0.0:
            continue
        m = tensor.spatial(0.0, r, orbits.EQUATOR, *orbits.equatorial_velocity(0.0, x, ell, r))
        u = ell**2 / r**2
        expected = np.array([-2 - 3 * u, 1.0, 1 + 3 * u]) / r**3
        assert np.allclose(np.linalg.eigvalsh(m), expected, rtol=1e-13, atol=1e-15)


@pytest.mark.parametrize("a", [0.3, 0.75, 0.99])
@pytest.mark.parametrize("x", [-1.0, 1.0])
def test_kerr_equatorial_stretching(a, x):
    """Equatorial Kerr orbits: stretching (2 + 3K/r^2)/r^3 with K = (L_z - a)^2 (E = 1)."""
    r_cap, _ = orbits.capture(a, x)
    for f in (1.0, 1.3, 3.0):
        r = r_cap * f
        ell = orbits.turning_point_l(a, x, r)
        k = (x * ell - a) ** 2
        assert orbits.stretching(a, x, ell, r) == pytest.approx((2 + 3 * k / r**2) / r**3, rel=1e-13)


# --------------------------------------------------------------------- orbits

def test_schwarzschild_capture():
    r, ell = orbits.capture(0.0, 0.3)
    assert r == pytest.approx(4.0, rel=1e-15)
    assert ell == pytest.approx(4.0, rel=1e-15)
    assert orbits.capture_stretching(0.0, 0.3) == pytest.approx(5 / 64, rel=1e-14)


@pytest.mark.parametrize("a", [0.0, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999])
def test_capture_poles_closed_form(a):
    for x, prograde in ((1.0, True), (-1.0, False)):
        r, ell = orbits.capture(a, x)
        r_eq, l_eq = orbits.equatorial_capture(a, prograde)
        assert r == pytest.approx(r_eq, rel=1e-14)
        assert ell == pytest.approx(l_eq, rel=1e-14)


def test_capture_is_double_root():
    for a in (0.3, 0.75, 0.99):
        x = np.linspace(-1, 1, 41)
        r, ell = orbits.capture(a, x)
        scale = r**3
        assert np.abs(orbits.radial_cubic(a, x, ell, r) / scale).max() < 1e-13
        assert np.abs(orbits.radial_cubic_dr(a, x, ell, r) / r**2).max() < 1e-13
        assert np.all(r > orbits.horizon(a))


def test_capture_matches_wolfram_nodes():
    data = load("wolfram/lcap_vs_chi.json")
    errors = [abs(orbits.capture(row["spin"], row["chi"])[1] / row["Lcap"] - 1)
              for row in data["rows"]]
    assert len(errors) == 363
    assert max(errors) < 1e-12


def test_turning_point_branch():
    for a in (0.0, 0.5, 0.99):
        for x in (-1.0, -0.3, 0.4, 0.9, 1.0):
            r_cap, l_cap = orbits.capture(a, x)
            assert orbits.turning_point_l(a, x, r_cap) == pytest.approx(l_cap, rel=1e-14)
            r = r_cap * np.array([1.0, 1.001, 1.01, 1.5, 3.0, 10.0])
            ell = orbits.turning_point_l(a, x, r)
            assert np.all(np.diff(ell) > 0)
            assert np.abs(orbits.radial_cubic(a, x, ell, r) / r**3).max() < 1e-13
            for rr, ll in zip(r[2:], ell[2:]):  # well away from the double root
                assert orbits.pericentre(a, x, ll) == pytest.approx(rr, rel=1e-12)


def test_pericentre_nan_when_captured():
    _, l_cap = orbits.capture(0.99, 0.2)
    assert np.isnan(orbits.pericentre(0.99, 0.2, 0.9 * l_cap))


# ---------------------------------------------------------- tidal disruption

def schwarzschild_tide(ell):
    """Tide at which L is the Schwarzschild disruption boundary (closed form)."""
    r = (ell**2 + ell * np.sqrt(ell**2 - 16)) / 4
    return 2 / r**3 * (1 + 1.5 * ell**2 / r**2)


def test_tde_root_matches_wolfram_reference():
    """reference_output/ltdesol_vs_chi.json (1e7 M_sun; the tide used is not recorded).

    The a = 0 rows fix the tide through the Schwarzschild closed form; the
    a = 0.5 and 0.99 rows then test the Kerr computation independently.
    """
    data = load("wolfram/ltdesol_vs_chi.json")
    rows0 = [r for r in data["rows"] if r["spin"] == 0.0]
    tides = np.array([schwarzschild_tide(r["Ltdesol"]) for r in rows0])
    assert np.ptp(tides) < 1e-14 * tides.mean()
    tide = tides.mean()
    for spin in data["spins"]:
        rows = [r for r in data["rows"] if r["spin"] == spin]
        x = np.array([r["chi"] for r in rows])
        ref = np.array([r["Ltdesol"] for r in rows])
        _, ell = kb.tde_root(spin, x, tide)
        assert np.abs(ell / ref - 1).max() < 1e-9, spin


@pytest.mark.parametrize("index", [0, 1])
def test_tde_root_matches_wolfram_x201(index):
    table = load("wolfram/ltde_a099_x201.json")["tables"][index]
    x = np.array(table["x"])
    _, ell = kb.tde_root(table["spin"], x, table["critical_tide"])
    assert np.abs(ell / np.array(table["L_tde"]) - 1).max() < 1e-9
    _, l_cap = orbits.capture(table["spin"], x)
    assert np.abs(l_cap / np.array(table["L_cap"]) - 1).max() < 1e-12


def test_fig1_crossing_matches_wolfram():
    table = load("wolfram/ltde_a099_x201.json")["tables"][1]
    cross = table["crossing"]
    x1, x2 = kb.disruption_interval(0.99, cross["critical_tide"])
    assert x2 == 1.0
    assert x1 == pytest.approx(cross["x_cross"], abs=1e-12)
    assert orbits.capture(0.99, x1)[1] == pytest.approx(cross["L_cross"], rel=1e-12)


def test_tde_root_residual():
    tide = kb.critical_tide(1e7)
    x = np.linspace(-1, 1, 33)
    r, ell = kb.tde_root(0.99, x, tide)
    assert np.abs(orbits.stretching(0.99, x, ell, r) / tide - 1).max() < 1e-13
    _, l_cap = orbits.capture(0.99, x)
    assert np.all(ell > l_cap)


def test_tde_root_nan_without_disruption():
    tide = kb.critical_tide(8e7)
    _, ell = kb.tde_root(0.99, np.array([-0.9, 0.5]), tide)
    assert np.isnan(ell[0]) and np.isfinite(ell[1])


# ---------------------------------------------------------- constants, Hills

def test_tide_mass_inverse_and_scaling():
    star = Star(mass=0.5, radius=0.7, eta=2.0)
    for m in (1e6, 3.3e7, 5e8):
        assert kb.mass_from_tide(kb.critical_tide(m, star), star) == pytest.approx(m, rel=1e-14)
    base = kb.critical_tide(1e7)
    assert kb.critical_tide(2e7) == pytest.approx(4 * base, rel=1e-15)
    assert kb.critical_tide(1e7, star) == pytest.approx(base * 2.0 * 0.5 / 0.7**3, rel=1e-14)


def test_hills_schwarzschild_closed_form():
    h = kb.hills_thresholds(0.0)
    for tide in (h.tide_onset, h.tide_polar, h.tide_prograde, h.tide_hills):
        assert tide == pytest.approx(5 / 64, rel=1e-14)
    assert h.mass_hills == pytest.approx(kb.mass_from_tide(5 / 64), rel=1e-14)
    assert h.mass_hills == pytest.approx(9.0e7, rel=0.01)  # letter: 9.0e7


def test_letter_hills_numbers():
    h = kb.hills_thresholds(0.99)
    assert round(h.mass_hills / 1e8, 1) == 5.9      # M_Hills(a = 0.99)
    assert round(h.mass_polar / 1e8, 1) == 1.3      # x_cross = 0
    assert round(h.mass_prograde / 1e8, 3) == 5.433  # island starts
    assert round(h.mass_hills / 1e8, 3) == 5.885
    assert h.x_hills == pytest.approx(0.875, abs=1e-3)  # off-equatorial island


def test_crossing_regimes_and_island():
    h = kb.hills_thresholds(0.99)
    below = kb.KerrBoundary(0.99, 0.9 * h.mass_onset)
    assert below.interval == (-1.0, 1.0) and below.kinks == ()
    poles = np.array([-1.0, 1.0])
    assert np.all(below.l_tde(poles) > below.l_cap(poles))    # poles are ordinary points
    single = kb.KerrBoundary(0.99, 8e7)
    assert single.interval[1] == 1.0 and len(single.kinks) == 1
    assert single.l_tde(1.0) > single.l_cap(1.0) and np.isnan(single.l_tde(-1.0))
    island = kb.KerrBoundary(0.99, 0.5 * (h.mass_prograde + h.mass_hills))
    x1, x2 = island.interval
    assert -1 < x1 < h.x_hills < x2 < 1 and island.kinks == (x1, x2)
    above = kb.KerrBoundary(0.99, 1.01 * h.mass_hills)
    assert above.interval is None and above.kinks == ()

    # L_lc is continuous at the kinks and L_tde >= L_cap inside the island
    for e in (x1, x2):
        for d in (1e-9, -1e-9):
            assert island.l_lc(e + d) == pytest.approx(island.l_cap(e), rel=1e-6)
    x = np.linspace(x1, x2, 41)[1:-1]
    assert np.all(island.l_tde(x) > island.l_cap(x))
    outside = np.array([-0.5, 0.0, 0.5 * (x2 + 1)])
    assert np.all(np.isnan(island.l_tde(outside)))
    assert np.allclose(island.l_lc(outside), island.l_cap(outside))


# ---------------------------------------------------------- quadratures, numbers

def test_capture_ratio():
    assert kb.capture_ratio(0.99) == pytest.approx(
        (orbits.capture(0.99, -1.0)[1] / orbits.capture(0.99, 1.0)[1]) ** 2, rel=1e-14)
    assert round(kb.capture_ratio(0.99), 2) == 4.80


def test_mean_l2_converged():
    b = kb.KerrBoundary(0.99, 1e7)
    for which in ("cap", "tde", "lc"):
        q = b.mean_l2(which)
        assert q.error < 1e-10 * q.value
    assert b.mean_l2("tde").value == pytest.approx(b.mean_l2("lc").value, rel=1e-14)
    assert kb.KerrBoundary(0.0, 1e7).mean_l2("cap").value == pytest.approx(16.0, rel=1e-14)


def test_mean_l2_with_kink():
    b = kb.KerrBoundary(0.99, 8e7)
    q = b.mean_l2("lc")
    assert q.error < 1e-10 * q.value
    assert q.value > b.mean_l2("cap").value
    with pytest.raises(ValueError):
        b.mean_l2("tde")


def test_letter_legendre_coefficients():
    c = kb.KerrBoundary(0.99, 1e7).legendre("tde", lmax=4)
    assert c.value[0] == pytest.approx(1.0, rel=1e-13)
    assert round(c.value[1], 4) == -0.0797
    assert round(c.value[2], 4) == 0.0041
    assert np.all(c.error < 1e-10)
    # shape integrates P_l exactly when L^2 is a polynomial: Schwarzschild is constant
    c0 = kb.KerrBoundary(0.0, 1e7).legendre("tde", lmax=3)
    assert np.allclose(c0.value, [1, 0, 0, 0], atol=1e-13)
