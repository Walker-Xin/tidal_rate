"""Fig. 1. Kerr loss boundaries and Hills masses in solar units.

figure1_curves.csv: L_cap(x) and L_tde(x) per mass, empty where no disruption survives.
hills_thresholds.csv: onset, polar, prograde and Hills masses per spin.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from tidal_rate.constants import Star
from tidal_rate.kerr import boundaries as kb
from tidal_rate.kerr import orbits
from tidal_rate.kerr.tensor import default_tensor
from tidal_rate.runner import Campaign


def number(value, error, basis, definition):
    return {"value": float(value), "error": float(error), "error_basis": basis,
            "definition": definition}


def figure1(cfg, star):
    spin, masses = cfg["spin"], cfg["masses"]
    bounds = [kb.KerrBoundary(spin, m, star) for m in masses]
    kinks = sorted({k for b in bounds for k in b.kinks})
    x = np.unique(np.r_[np.linspace(-1.0, 1.0, cfg["n_x"]), kinks])
    columns = {"x": x, "L_cap": bounds[0].l_cap(x)}
    for m, b in zip(masses, bounds):
        columns[f"L_tde_M{m:.0e}".replace("+0", "").replace("+", "")] = b.l_tde(x)
    return columns, bounds


def write_csv(path, columns):
    names = list(columns)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(names)
        for row in zip(*(columns[n] for n in names)):
            w.writerow(["" if np.isnan(v) else repr(float(v)) for v in row])


def main(argv=None):
    c = Campaign("boundaries", Path(__file__), argv, __doc__.splitlines()[0])
    with c.recorder.solve("boundaries", "all"):
        numbers, curves, rows, meta_extra = compute(c.config)
    c.check_unchanged()
    write_csv(c.output / "figure1_curves.csv", curves)
    write_csv(c.output / "hills_thresholds.csv", rows)
    c.write_json("numbers.json", numbers)
    c.write_json("meta.json", c.meta(**meta_extra, records=c.recorder.as_dicts()))
    print(f"boundaries: wrote {c.output} in {c.recorder.total_seconds():.1f} s")
    return c.output


def compute(cfg):
    star = Star(**cfg["star"])
    noise = cfg["errors"]["stretching_rel_noise"]
    tensor = default_tensor()

    # Fig. 1 -------------------------------------------------------------------
    curves, _ = figure1(cfg["figure1"], star)

    # Hills thresholds ----------------------------------------------------------
    thresholds = {a: kb.hills_thresholds(a, star) for a in cfg["hills"]["spins"]}
    rows = {"spin": [], "M_onset": [], "M_polar": [], "M_prograde": [], "M_hills": [],
            "x_hills": [], "tide_onset": [], "tide_polar": [], "tide_prograde": [], "tide_hills": []}
    for a, h in thresholds.items():
        rows["spin"].append(a)
        for k in ("onset", "polar", "prograde", "hills"):
            rows[f"M_{k}"].append(getattr(h, f"mass_{k}"))
            rows[f"tide_{k}"].append(getattr(h, f"tide_{k}"))
        rows["x_hills"].append(h.x_hills)
    rows = {k: np.array(v) for k, v in rows.items()}
    # numbers --------------------------------------------------------------------
    nc = cfg["numbers"]
    spin = nc["spin"]
    mass_err = 0.5 * noise  # M ∝ sqrt(tide)
    numbers = {}

    ratio = kb.capture_ratio(spin)
    numbers["R_cap_ratio"] = number(
        ratio, 4 * np.finfo(float).eps * ratio, "rounding (closed form)",
        f"R_cap^max/R_cap^min = (L_cap(-1)/L_cap(+1))^2 at a = {spin}")

    legendre = kb.KerrBoundary(spin, nc["legendre_mass"], star).legendre(
        "tde", nc["legendre_lmax"], nc["quadrature_nodes"])
    for ell in (1, 2):
        numbers[f"c{ell}"] = number(
            legendre.value[ell], legendre.error[ell],
            f"|Q(n) - Q(2n)|, n = {nc['quadrature_nodes']} Gauss nodes",
            f"Legendre c_{ell} of L_tde^2/<L_tde^2>_x at a = {spin}, "
            f"M = {nc['legendre_mass']:.0e} M_sun")

    tide = kb.critical_tide(nc["crossing_mass"], star)
    x_cross = kb.disruption_interval(spin, tide)[0]
    h = 1e-6
    ds = (orbits.capture_stretching(spin, x_cross + h) - orbits.capture_stretching(spin, x_cross - h)) / (2 * h)
    numbers["x_cross_M8e7"] = number(
        x_cross, noise * tide / abs(ds), f"S perturbed by {noise:g} (relative)",
        f"x where L_tde meets L_cap at a = {spin}, M = {nc['crossing_mass']:.0e} M_sun")

    for a, hth in thresholds.items():
        tag = f"a{a:g}".replace(".", "")
        numbers[f"M_hills_{tag}"] = number(
            hth.mass_hills, mass_err * hth.mass_hills, f"S perturbed by {noise:g} (relative)",
            f"Hills mass max_x M_cross(x) at a = {a} [M_sun]")
        if a > 0:
            island = 0 < hth.x_hills < 1
            for k, text in (("onset", "crossing onset (x = -1)"),
                            ("polar", "x_cross = 0"),
                            ("prograde", "prograde crossing (x = +1)"
                             + ("; double-crossing island up to M_hills" if island
                                else "; equals M_hills (no island)"))):
                m = getattr(hth, f"mass_{k}")
                numbers[f"M_{k}_{tag}"] = number(
                    m, mass_err * m, f"S perturbed by {noise:g} (relative)",
                    f"{text} at a = {a} [M_sun]")
        if 0 < hth.x_hills < 1:
            xs = hth.x_hills + np.array([-1e-3, 0.0, 1e-3])
            s = orbits.capture_stretching(a, xs)
            curvature = abs(s[0] - 2 * s[1] + s[2]) / 1e-6
            numbers[f"x_hills_{tag}"] = number(
                hth.x_hills, np.sqrt(2 * noise * hth.tide_hills / curvature) + 1e-11,
                f"S perturbed by {noise:g} (second order at the maximum) + xatol",
                f"inclination of the off-equatorial Hills mass at a = {a}")

    return numbers, curves, rows, {"inputs_tensor_sha256": tensor.sha256}


if __name__ == "__main__":
    main()
