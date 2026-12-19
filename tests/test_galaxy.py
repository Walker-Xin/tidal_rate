"""Tests for tidal_rate.galaxy."""
import math

import numpy as np
import pytest
from scipy.integrate import quad

from tidal_rate.constants import GM_SUN_SI
from tidal_rate.galaxy import rates
from tidal_rate.galaxy.dehnen import DehnenGalaxy
from tidal_rate.transport import sink


@pytest.fixture(scope="module")
def hernquist():
    return DehnenGalaxy(1.0, 500.0)


# ------------------------------------------------------------------ profile

def test_normalisation(hernquist):
    G = hernquist
    assert G.mass_stars(1.0) == pytest.approx(2.0, rel=1e-14)          # 2 M_bh inside r_h
    assert G.a == pytest.approx((500 / 2) ** 0.5 - 1)
    assert G.mass_stars(1e12) == pytest.approx(500.0, rel=1e-10)
    r = np.geomspace(1e-3, 1e3, 9)
    m_num = [quad(lambda x: 4 * math.pi * x * x * float(G.density(x)), 0, rr, limit=200)[0] for rr in r]
    assert np.allclose(m_num, G.mass_stars(r), rtol=1e-9)


def test_hernquist_potential_and_poisson(hernquist):
    G = hernquist
    r = np.geomspace(1e-4, 1e4, 41)
    assert np.allclose(G.psi(r), 1 / r + 500 / (r + G.a), rtol=1e-13)  # gamma = 1 closed form
    lap = G.d2psi_dr2(r) + 2 * G.dpsi_dr(r) / r                         # = -4 pi rho
    # each term of the Laplacian is ~2(1+M)/r^3; check the cancellation to that scale
    scale = 2 * (1 + G.mass_stars(r)) / r**3
    assert np.all(np.abs(lap + 4 * math.pi * G.density(r)) < 1e-13 * scale + 1e-9 * 4 * math.pi * G.density(r))
    assert np.allclose(G.radius(G.psi(r)), r, rtol=1e-13)


# --------------------------------------------------------------------- DF

def test_density_recovered_from_df(hernquist):
    r = np.geomspace(1e-4, 1e4, 41)
    assert np.abs(hernquist.density_from_df(r) / hernquist.density(r) - 1).max() < 1e-7


def test_df_table_matches_direct_eddington(hernquist):
    e = np.geomspace(1e-6, 5e6, 400) * 1.0013
    err = max(abs(hernquist.g(x) / hernquist.g_direct(x) - 1) for x in e)
    assert err < 1e-7


def test_df_tails(hernquist):
    G = hernquist
    small = np.array([1e-9, 1e-8])
    assert np.log(G.g(small[1]) / G.g(small[0])) / np.log(10) == pytest.approx(2.5, abs=1e-6)
    big = np.array([1e5, 1e6])
    slope = np.log(G.g_direct(big[1]) / G.g_direct(big[0])) / np.log(10)
    assert slope == pytest.approx(1.0 - 1.5, abs=2e-3)                  # e^(gamma - 3/2)


def test_i0_is_the_df_integral(hernquist):
    G = hernquist
    for e in (0.01, 1.0, 20.0, 1e3):
        pts = [v for v in (16.95, 32.62, 43.53) if v < e]
        exact = quad(G.g_direct, 0, e, limit=400, epsrel=1e-12, points=pts or None)[0]
        assert G.i0(e) == pytest.approx(exact, rel=1e-7)


# ----------------------------------------------------------------- orbits

def test_orbit_quantities(hernquist):
    G = hernquist
    for e in (0.5, 5.0, 50.0, 5e3):
        c = G.coefficients(e)
        assert float(G.psi(c["ra"])) == pytest.approx(e, rel=1e-14)
        rc = c["rc"]
        assert float(G.psi(rc) + 0.5 * rc * G.dpsi_dr(rc)) == pytest.approx(e, rel=1e-12)
        assert c["lc2"] == pytest.approx(-rc**3 * float(G.dpsi_dr(rc)), rel=1e-14)
    # Kepler limit deep inside r_h: P = 2 pi / (2 e)^(3/2)
    c = G.coefficients(1e5)
    assert c["period"] == pytest.approx(2 * math.pi / (2e5) ** 1.5, rel=2e-3)


def test_h_against_nested_quadrature(hernquist):
    """h(e) = 2 h0 + 3 h_1/2 - h_3/2 by independent adaptive quadrature at one energy."""
    G, e = hernquist, 5.0
    c = G.coefficients(e)
    ra = c["ra"]

    breaks = [float(G.psi(rb)) for rb in (G.a, 1.0, 0.1)]

    def inner(r, n):
        """int_e^psi g (psi - e')^n de' / (psi - e)^n with QUADPACK's algebraic weight at e' = psi."""
        p = float(G.psi(r))
        edges = [e] + [b for b in breaks if e < b < p] + [p]
        total = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            if hi < p:
                total += quad(lambda ep: float(G.g(ep)) * (p - ep) ** n, lo, hi, limit=200, epsrel=1e-12)[0]
            else:
                total += quad(lambda ep: float(G.g(ep)), lo, hi, weight="alg", wvar=(0, n),
                              limit=200, epsrel=1e-12)[0]
        return total / (p - e) ** n

    def outer(n):
        # r = ra sin^2(t): dr / sqrt(psi - e) is regular
        f = lambda t: (ra * math.sin(t) ** 2) ** 2 * 2 * ra * math.sin(t) * math.cos(t) \
            / math.sqrt(float(G.psi(ra * math.sin(t) ** 2)) - e) * (inner(ra * math.sin(t) ** 2, n) if n else 1.0)
        return quad(f, 0, math.pi / 2, limit=200, epsrel=1e-10)[0]

    h = 2 * outer(0) * G.i0(e) + 3 * outer(0.5) - outer(1.5)
    assert c["h"] == pytest.approx(h, rel=1e-7)


# ------------------------------------------------------------------ rates

def test_scales():
    sc = rates.scales(7.58e6)
    assert sc.sigma == pytest.approx(1e5, rel=1e-15)
    assert sc.rh == pytest.approx(GM_SUN_SI * 7.58e6 / 1e10, rel=1e-15)
    assert sc.ln_lambda == pytest.approx(math.log(7.58e6))
    assert 0.1 < rates.scales(1e7).rh_pc < 10


def test_full_cone_closed_form(hernquist):
    """Prefactor x (full-cone flux 2/q over x) = 4 pi^2 (M/m) L_lc^2 g (sigma/r_h), node by node."""
    sc = rates.scales(8e7)
    for ra in (0.03, 1.0, 30.0):
        n = rates.make_node(hernquist, sc, 32.0, ra)
        assert n.prefactor * 2 / n.q == pytest.approx(n.full_cone, rel=1e-13)
        # the dimensionless flux tends to 2/q when q >> 1
        assert 2 * float(sink.slice_flux(n.r0, 1e6 * n.r0)) * 1e6 == pytest.approx(2.0, rel=1e-4)


def test_apocentre_grid(hernquist):
    sc = rates.scales(8e7)
    g = rates.apocentre_grid(hernquist, sc, 32.0, 1.6, n_nodes=25)
    assert len(g.nodes) == 25 and np.all(np.diff(g.u) > 0)
    t = g.info["truncated_fraction"]["isotropic"]
    assert t["outer"] < 1e-4 and t["inner"] < 1e-4
    assert max(n.r0 for n in g.nodes) * 1.6 <= 0.05
    with pytest.raises(ValueError):
        rates.apocentre_grid(hernquist, sc, 32.0, 1.6, n_nodes=24)


def test_energy_quadrature_converges(hernquist):
    """Isotropic Lambda = 0 rate with 13, 25, 49 nodes: Simpson converges fast."""
    sc = rates.scales(8e7)
    out = []
    for n in (13, 25, 49):
        g = rates.apocentre_grid(hernquist, sc, 32.0, 1.0, n_nodes=n)
        vals = [rates.isotropic_weight(nd) for nd in g.nodes]
        out.append(rates.integrate(g.u, vals)[0])
    d1, d2 = abs(out[0] - out[1]), abs(out[1] - out[2])
    assert d2 < 1e-4 * out[2] and d2 < d1 / 4


def test_band_proxy_extends_the_range(hernquist):
    """A nested band weight can only widen the retained energy range."""
    from tidal_rate.config import load_grid_rules
    from tidal_rate.transport.grid import LossBoundary
    B = LossBoundary({"lc": lambda x: np.full_like(np.asarray(x, float), 1.2),
                      "cap": lambda x: np.full_like(np.asarray(x, float), 1.0)})
    sc = rates.scales(3e8)
    base = rates.apocentre_grid(hernquist, sc, 32.0, 1.2, n_nodes=25)
    both = rates.apocentre_grid(hernquist, sc, 32.0, 1.2, n_nodes=25,
                                proxies={"isotropic": rates.isotropic_weight,
                                         "band": rates.band_weight(B, load_grid_rules().half)})
    assert both.info["ra_min"] <= base.info["ra_min"] and both.info["ra_max"] >= base.info["ra_max"] * (1 - 1e-12)
    for t in both.info["truncated_fraction"].values():
        assert t["outer"] < 1e-4 and t["inner"] < 1e-4
