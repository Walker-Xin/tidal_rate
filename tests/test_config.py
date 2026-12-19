"""Grid rules (configs/grid_rules.toml) and the error policy."""
import numpy as np
import pytest

from tidal_rate.config import load_grid_rules
from tidal_rate.transport.grid import GridSpec

STUDY_BASE = GridSpec(c=0.4, ds_floor=0.02, growth=1.3, ds_max=1.0, pad=4, n_x=32)


def test_production_is_level_3_of_the_study():
    rules = load_grid_rules()
    expect = STUDY_BASE.refined(3)
    p = rules.production
    for field in ("c", "ds_floor", "ds_max", "pad", "n_x", "x_refine", "quad", "rmin_factor", "cut_cell"):
        assert getattr(p, field) == pytest.approx(getattr(expect, field)), field
    assert p.growth == pytest.approx(expect.growth, rel=1e-4)
    h = rules.half
    assert h.x_refine * 2 == p.x_refine and h.pad * 2 == p.pad and h.c == pytest.approx(2 * p.c)


def test_coarsened_inverts_refined():
    s = STUDY_BASE.refined(3)
    back = s.coarsened(3)
    assert back.c == pytest.approx(STUDY_BASE.c) and back.pad == STUDY_BASE.pad
    assert back.growth == pytest.approx(STUDY_BASE.growth) and back.x_refine == 1
    with pytest.raises(ValueError):
        STUDY_BASE.coarsened(1)        # pad 4 / x_refine 1 cannot be halved


def test_error_policy_regimes():
    e = load_grid_rules().errors
    assert e.order_for(0.0025, 1e-4) == e.order        # ds_min < sqrt(q)
    assert e.order_for(0.0025, 1e-8) == e.empty_cone_order
    # p = 2: safety * |d| / 3; p = 1: empty-cone safety * |d|
    assert e.estimate(1.03, 1.0, 2.0) == pytest.approx(e.safety * 0.03 / 3)
    assert e.estimate(1.03, 1.0, 1.0) == pytest.approx(e.empty_cone_safety * 0.03)
    assert np.allclose(e.estimate(np.array([1.0, 2.0]), np.array([1.0, 2.5]), 2.0), [0, e.safety * 0.5 / 3])


def test_time_and_dipole_rules():
    rules = load_grid_rules()
    assert rules.time.levels == 0 and rules.time.n == 256
    assert rules.time_half.n == 128 and rules.time_order == 1.0
    assert rules.dipole.c == pytest.approx(rules.production.c / 4)
    assert rules.dipole_half.c == pytest.approx(rules.production.c / 2)


def test_one_dimensional_time_rule():
    rules = load_grid_rules()
    assert rules.time_for(1.0) == (rules.time, rules.time_half)
    assert rules.time_for(float("inf"))[0].n == 2048
    assert rules.time_for(0.0, one_dimensional=True)[1].n == 1024


def test_energy_rules():
    rules = load_grid_rules()
    assert (rules.energy["n_nodes"] - 1) % 4 == 0
    assert rules.energy["weight_cutoff"] == 1e-4 and rules.energy["rlc_max"] == 0.05
    assert rules.galaxy["df_table"] >= 9600
