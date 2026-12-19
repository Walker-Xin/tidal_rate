"""Run the boundaries campaign in full (it takes about a second) and check its outputs."""
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def output(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("boundaries_campaign", REPO / "campaigns/boundaries.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    out = tmp_path_factory.mktemp("boundaries")
    module.main(["--output", str(out)])
    return out


def read_csv(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    return {k: np.array([float(r[k]) if r[k] else np.nan for r in rows]) for k in rows[0]}


def test_outputs_exist(output):
    for name in ("figure1_curves.csv", "hills_thresholds.csv", "numbers.json", "meta.json"):
        assert (output / name).is_file()
    meta = json.loads((output / "meta.json").read_text())
    assert meta["inputs"]["inputs/Cloc_kerr.wl"].startswith("84aaaa46")


def test_numbers_match_letter(output):
    n = json.loads((output / "numbers.json").read_text())
    assert round(n["R_cap_ratio"]["value"], 2) == 4.80
    assert round(n["c1"]["value"], 4) == -0.0797
    assert round(n["c2"]["value"], 4) == 0.0041
    assert round(n["x_cross_M8e7"]["value"], 2) == -0.44
    assert round(n["M_hills_a0"]["value"] / 1e7, 1) == 9.0
    assert round(n["M_hills_a099"]["value"] / 1e8, 1) == 5.9
    assert round(n["M_polar_a099"]["value"] / 1e8, 1) == 1.3
    assert round(n["M_prograde_a099"]["value"] / 1e8, 3) == 5.433
    assert round(n["M_hills_a099"]["value"] / 1e8, 3) == 5.885
    assert round(n["x_hills_a099"]["value"], 3) == 0.875
    for entry in n.values():
        assert 0 <= entry["error"] < 1e-6 * max(1.0, abs(entry["value"]))


def test_figure1_curves(output):
    c = read_csv(output / "figure1_curves.csv")
    n = json.loads((output / "numbers.json").read_text())
    x = c["x"]
    assert x[0] == -1.0 and x[-1] == 1.0 and np.all(np.diff(x) > 0)
    assert np.all(c["L_tde_M1e7"] > c["L_cap"])          # no crossing at 1e7
    x_cross = n["x_cross_M8e7"]["value"]
    k = np.flatnonzero(x == x_cross)
    assert k.size == 1                                    # the kink is a node
    assert c["L_tde_M8e7"][k[0]] == c["L_cap"][k[0]]
    assert np.all(np.isnan(c["L_tde_M8e7"][x < x_cross]))
    assert np.all(c["L_tde_M8e7"][x > x_cross] > c["L_cap"][x > x_cross])
    assert np.all(np.diff(c["L_cap"]) < 0)
