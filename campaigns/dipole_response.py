"""Fig. 3. Weak-dipole response. Residuals include samples between the plotted markers.

analytic.csv: steady-sink A_Lambda and F on the dense q grid.
periodic.csv: periodic tangent; delta_A = A_sink/A_phase - 1, delta_0 = F_sink/F_phase - 1.
display marks the plotted q values.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from tidal_rate.config import load_grid_rules
from tidal_rate.runner import Campaign
from tidal_rate.transport import dipole

NAME = "dipole_response"


def grid(section):
    return np.logspace(section["log10_q_min"], section["log10_q_max"], section["n_q"])


def tangent(c, case, q, r0, lam, level, time_level, rules):
    from tidal_rate.runner import grid_spec
    ts = rules.time_1d if time_level == "production" else rules.time_1d_half
    with c.recorder.solve("dipole_periodic", case, q=q, lam=lam, level=level, time=time_level) as rec:
        F, A, d = dipole.periodic_tangent(q, r0, lam, grid_spec(level, rules), ts)
        rec.unknowns = d["tangent"]["unknowns"]
        rec.phase_steps = d["tangent"]["phase_steps"]
        rec.gmres_iterations = d["spherical"]["gmres_iterations"] + d["tangent"]["gmres_iterations"]
    return F, A, d


def main(argv=None):
    c = Campaign(NAME, Path(__file__), argv, __doc__.splitlines()[0], config_name="dipole")
    cfg, rules = c.config, load_grid_rules()
    pol, r0 = rules.errors, cfg["r0"]
    analytic_rows = []
    for lam in cfg["lambdas"]:
        with c.recorder.solve("dipole_analytic", f"analytic_L{lam:g}", n=cfg["analytic"]["n_q"]):
            for q in grid(cfg["analytic"]):
                F, A = dipole.sink_response(q, r0, lam)
                analytic_rows.append({"q": float(q), "lambda": lam, "A_sink": A, "F_sink": F})
    periodic_rows = []
    for lam in cfg["lambdas"]:
        display = grid(cfg["periodic"])
        for q in np.union1d(display, cfg["periodic"].get("extra_q", [])):
            F, A, d = tangent(c, f"periodic_q{q:.6g}_L{lam:g}", q, r0, lam, "dipole", "production", rules)
            Fh, Ah, _ = tangent(c, f"periodic_q{q:.6g}_L{lam:g}_half", q, r0, lam, "dipole_half", "production", rules)
            Ft, At, _ = tangent(c, f"periodic_q{q:.6g}_L{lam:g}_time", q, r0, lam, "dipole", "half", rules)
            p = pol.order_for(dipole.spherical_grid(r0, q, rules.dipole).ds_min, q)
            A_err = float(pol.estimate(A, Ah, p) + pol.estimate(A, At, rules.time_order))
            F_err = float(pol.estimate(F, Fh, p) + pol.estimate(F, Ft, rules.time_order))
            Fs, As = dipole.sink_response(q, r0, lam)
            periodic_rows.append({"q": float(q), "lambda": lam,
                                  "display": bool(np.isclose(display, q, rtol=1e-12).any()), "A_phase": A, "A_phase_err": A_err,
                                  "F_phase": F, "F_phase_err": F_err, "A_sink": As, "F_sink": Fs,
                                  "delta_A": As / A - 1, "delta_A_err": As / A * A_err / A,
                                  "delta_0": Fs / F - 1, "delta_0_err": Fs / F * F_err / F})
    numbers = {
        "A_limit_L1": {"value": (1 + r0) / (2 * (1 - r0)), "error": 0.0,
                       "definition": "empty-cone limit of A for Lambda = 1: (1 + R0)/(2(1 - R0))"},
        "A_limit_L0": {"value": 1 / np.log(1 / r0), "error": 0.0,
                       "definition": "empty-cone limit of A for Lambda = 0: 1/ln(1/R0)"},
        "A_small_q_L1": {"value": dipole.sink_response(1e-8, r0, 1.0)[1], "error": 0.0,
                         "definition": "analytic A at q = 1e-8, Lambda = 1"},
        "A_small_q_L0": {"value": dipole.sink_response(1e-8, r0, 0.0)[1], "error": 0.0,
                         "definition": "analytic A at q = 1e-8, Lambda = 0"},
        "A_full_cone": {"value": dipole.sink_response(1e8, r0, 1.0)[1], "error": 0.0,
                        "definition": "analytic A at q = 1e8 (full-cone limit 1)"},
    }
    l1 = [r for r in periodic_rows if r["lambda"] == 1.0]
    for key in ("delta_A", "delta_0"):
        worst = max(l1, key=lambda r: abs(r[key]))
        numbers[f"max_abs_{key}_L1"] = {"value": abs(worst[key]), "error": worst[f"{key}_err"],
                                        "at_q": worst["q"],
                                        "definition": f"max over the periodic q values of |{key}| at Lambda = 1"}
    c.write_csv("analytic.csv", analytic_rows)
    c.write_csv("periodic.csv", periodic_rows)
    c.write_json("numbers.json", numbers)
    c.write_json("meta.json", c.meta(records=c.recorder.as_dicts(), seconds=c.recorder.total_seconds()))
    print(f"{NAME}: wrote {c.output} ({c.recorder.total_seconds():.0f} s)")


if __name__ == "__main__":
    main()
