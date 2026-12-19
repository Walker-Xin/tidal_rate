"""Each figure script runs on a small synthetic results/ tree; style and size are fixed."""
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
import style as plotting  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
# exact pixel sizes of the letter figures (fixed canvas, 360 dpi)
LETTER_PNG = {"figure_loss_boundaries": (1225, 710), "figure_kerr_capture_sink_pericentre": (1225, 922),
              "figure_dipole_sink_benchmark": (1225, 822), "figure_hills_galaxy_rates": (1225, 862)}


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader(); w.writerows(rows)


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    r = tmp_path_factory.mktemp("results")
    x = np.linspace(-1, 1, 401)
    cap = 3.5 - 1.3 * x
    write(r / "boundaries/figure1_curves.csv",
          [{"x": a, "L_cap": b, "L_tde_M1e7": b + 2.0, "L_tde_M8e7": "" if a < -0.44 else b + 0.6 * (a + 0.44)}
           for a, b in zip(x, cap)])
    (r / "boundaries/numbers.json").write_text(json.dumps({"x_cross_M8e7": {"value": -0.44},
                                                           "M_hills_a0": {"value": 6e8}, "M_hills_a075": {"value": 6e8}}))
    xc = -1 + (np.arange(256) + 0.5) / 128
    write(r / "kerr_capture/profiles.csv",
          [{"lambda": L, "x": a, "sink": 1 - s * a, "periodic": 1 - s * a} for L, s in (("0", .1), ("1", .5), ("inf", .8)) for a in xc])
    q = np.logspace(-4, 4, 50)
    write(r / "kerr_capture/rates.csv",
          [{"q": v, "lambda": L, "model": mod, "ratio": 1.5, "delta_F": d} for mod in ("sink", "periodic")
           for L, d in (("0", -.01), ("1", 0.0), ("inf", .02)) for v in q])
    (r / "kerr_capture/numbers.json").write_text(json.dumps({"full_cone_ratio": {"value": 1.93}}))
    write(r / "dipole_response/analytic.csv",
          [{"q": v, "lambda": L, "A_sink": a} for L, a in ((0, .3), (1, .7)) for v in np.logspace(-4, 4, 100)])
    write(r / "dipole_response/periodic.csv",
          [{"q": v, "lambda": L, "display": "True", "A_phase": a, "delta_A": .02, "delta_0": -.03}
           for L, a in ((0, .3), (1, .7)) for v in q])
    m = np.geomspace(1e7, 5.8e8, 12)
    rows = [{"spin": s, "mbh": v, "lambda": L, "model": mod, "Gamma_np": 1e-5 * (1e7 / v), "H_np": 0.3}
            for s, Ls in ((0.99, ("0", "1", "inf")), (0.75, ("1",)), (0.0, ("1",))) for L in Ls
            for mod in ("sink", "periodic") for v in m]
    write(r / "hills_galaxy/curves.csv", rows)
    (r / "hills_galaxy/numbers.json").write_text(json.dumps({"M_hills_a099": 5.885e8, "M_polar_a099": 1.276e8}))
    return r


@pytest.mark.parametrize("fig", ["fig1", "fig2", "fig3", "fig4"])
def test_figure_scripts(results, tmp_path, fig):
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(REPO / "figures" / f"{fig}.py"), "--results", str(results), "--output", str(out)],
                   check=True, cwd=REPO / "figures", capture_output=True)
    stem = plotting.STEMS[fig]
    assert (out / "pdf" / f"{stem}.pdf").is_file()
    assert Image.open(out / "png" / f"{stem}.png").size == LETTER_PNG[stem]


def test_style_parameters():
    import matplotlib.pyplot as plt
    assert plotting.WIDTH == pytest.approx(246 / 72.27)
    plotting.apply()
    assert plt.rcParams["pdf.fonttype"] == 42 and not plt.rcParams["text.usetex"]
    assert plt.rcParams["font.size"] == 8.2 and plt.rcParams["savefig.dpi"] == 360
    assert plt.rcParams["savefig.bbox"] is None or plt.rcParams["savefig.bbox"] == "standard"
    import matplotlib, scienceplots  # noqa: F401
    assert matplotlib.__version__ == "3.10.3"


def test_export_copies_kept_figures(tmp_path):
    import export
    assert export.main([str(tmp_path), "--no-render", "--dry-run"]) == 0
    assert not any(tmp_path.iterdir())
    export.main([str(tmp_path), "--no-render"])
    for stem in plotting.STEMS.values():
        for ext in ("pdf", "png"):
            assert (tmp_path / f"{stem}.{ext}").read_bytes() == (REPO / "figures/output" / ext / f"{stem}.{ext}").read_bytes()
