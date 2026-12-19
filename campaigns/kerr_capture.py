"""Fig. 2. Kerr capture profiles and hemisphere ratios.

The sink/periodic comparison is at q = 1. Check ratio_rel_err at small q,
where the prograde flux can approach zero under rapid mixing.

profiles.csv: unit-mean profile 2 (dF/dx)/F per angular cell at q = 1.
rates.csv: F, F- (x < 0), F+ (x > 0) and F-/F+; delta_F = F/F(Lambda = 1) - 1 in the same model.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from tidal_rate.config import load_grid_rules
from tidal_rate.kerr.boundaries import KerrBoundary
from tidal_rate.runner import INF, Campaign, timed_periodic, timed_sink

NAME = "kerr_capture"


def lam_label(lam):
    return "inf" if lam == INF else f"{lam:g}"


def q_grid(cfg, section="sweep"):
    s = cfg[section]
    return np.logspace(s["log10_q_min"], s["log10_q_max"], s["n_q"])


def rates_row(res):
    minus, plus = res.hemispheres()
    return {"total": res.total, "minus": minus, "plus": plus, "ratio": minus / plus}


def main(argv=None):
    c = Campaign(NAME, Path(__file__), argv, __doc__.splitlines()[0])
    cfg, rules = c.config, load_grid_rules()
    pol = rules.errors
    boundary = KerrBoundary.capture_only(cfg["spin"])
    r0, q1 = cfg["r0"], cfg["profiles"]["q"]

    profile_rows, rate_rows, numbers = [], [], {}
    for lam in cfg["lambdas"]:
        L = lam_label(lam)
        sink_p = timed_sink(c, f"profile_sink_L{L}", boundary, r0, q1, lam)
        if lam in (0.0, INF):
            sink_err = np.zeros_like(sink_p.profile)
        else:
            sink_h = timed_sink(c, f"profile_sink_L{L}_half", boundary, r0, q1, lam, level="half")
            p = pol.order_for(sink_p.diagnostics["ds_min"], q1)
            coarse = sink_p.coarsened(sink_h.x_faces) * 2 / sink_p.total
            err_half = pol.estimate(coarse, sink_h.profile, p)
            sink_err = np.repeat(err_half, len(sink_p.k) // len(sink_h.k))
        per_p = timed_periodic(c, f"profile_periodic_L{L}", boundary, r0, q1, lam)
        per_hs = timed_periodic(c, f"profile_periodic_L{L}_half_space", boundary, r0, q1, lam, level="half")
        per_ht = timed_periodic(c, f"profile_periodic_L{L}_half_time", boundary, r0, q1, lam, time_level="half")
        coarse = per_p.coarsened(per_hs.x_faces) * 2 / per_p.total
        p_per = pol.order_for(per_p.diagnostics["ds_min"], q1)
        e_space = np.repeat(pol.estimate(coarse, per_hs.profile, p_per), len(per_p.k) // len(per_hs.k))
        e_time = pol.estimate(per_p.profile, per_ht.profile, rules.time_order)
        x = 0.5 * (sink_p.x_faces[1:] + sink_p.x_faces[:-1])
        for j in range(len(x)):
            profile_rows.append({"lambda": L, "x_lo": sink_p.x_faces[j], "x_hi": sink_p.x_faces[j + 1], "x": x[j],
                                 "sink": sink_p.profile[j], "sink_err": sink_err[j],
                                 "periodic": per_p.profile[j], "periodic_err": e_space[j] + e_time[j]})
        for model, res, half_s, half_t in (("sink", sink_p, None if lam in (0.0, INF) else sink_h, None),
                                           ("periodic", per_p, per_hs, per_ht)):
            row = {"q": q1, "lambda": L, "model": model, **rates_row(res)}
            for key in ("total", "ratio"):
                err = 0.0
                if half_s is not None:
                    p_s = pol.order_for(res.diagnostics["ds_min"], q1)
                    err += float(pol.estimate(row[key], rates_row(half_s)[key], p_s)) / abs(row[key])
                if half_t is not None:
                    err += float(pol.estimate(row[key], rates_row(half_t)[key], rules.time_order)) / abs(row[key])
                row[f"{key}_rel_err"] = err
            rate_rows.append(row)

    # full-cone hemisphere ratio: dF/dx -> R_cap(x)/mu
    kb = KerrBoundary(cfg["spin"], 1.0)
    from numpy.polynomial.legendre import leggauss
    xg, wg = leggauss(64)
    lm = kb.l_cap(0.5 * (xg - 1)) ** 2 @ wg
    lp = kb.l_cap(0.5 * (xg + 1)) ** 2 @ wg
    numbers["full_cone_ratio"] = {"value": float(lm / lp), "error": 0.0,
                                  "definition": "int_{-1}^0 L_cap^2 dx / int_0^1 L_cap^2 dx"}

    for q in q_grid(cfg):
        rows = {}
        for lam in cfg["lambdas"]:
            L = lam_label(lam)
            res = timed_sink(c, f"sweep_q{q:.6g}_L{L}", boundary, r0, q, lam)
            row = {"q": float(q), "lambda": L, "model": "sink", **rates_row(res)}
            if lam in (0.0, INF):
                row["total_rel_err"] = row["ratio_rel_err"] = 0.0
            else:
                half = rates_row(timed_sink(c, f"sweep_q{q:.6g}_L{L}_half", boundary, r0, q, lam, level="half"))
                g_order = pol.order_for(res.diagnostics["ds_min"], q)
                for key in ("total", "ratio"):
                    row[f"{key}_rel_err"] = float(pol.estimate(row[key], half[key], g_order)) / abs(row[key])
            rows[L] = row
        for L, row in rows.items():
            row["delta_F"] = row["total"] / rows["1"]["total"] - 1
            row["delta_F_err"] = (row["total_rel_err"] + rows["1"]["total_rel_err"]) * abs(1 + row["delta_F"])
            rate_rows.append(row)

    # periodic sweep: production, half space and half time per point
    for q in q_grid(cfg, "periodic_sweep"):
        rows = {}
        for lam in cfg["lambdas"]:
            L = lam_label(lam)
            case = f"sweep_periodic_q{q:.6g}_L{L}"
            res = timed_periodic(c, case, boundary, r0, q, lam)
            half_s = rates_row(timed_periodic(c, case + "_half_space", boundary, r0, q, lam, level="half"))
            half_t = rates_row(timed_periodic(c, case + "_half_time", boundary, r0, q, lam, time_level="half"))
            row = {"q": float(q), "lambda": L, "model": "periodic", **rates_row(res)}
            p_s = pol.order_for(res.diagnostics["ds_min"], q)
            for key in ("total", "ratio"):
                row[f"{key}_rel_err"] = (float(pol.estimate(row[key], half_s[key], p_s))
                                         + float(pol.estimate(row[key], half_t[key], rules.time_order))) / abs(row[key])
            rows[L] = row
        for L, row in rows.items():
            row["delta_F"] = row["total"] / rows["1"]["total"] - 1
            row["delta_F_err"] = (row["total_rel_err"] + rows["1"]["total_rel_err"]) * abs(1 + row["delta_F"])
            rate_rows.append(row)

    # quoted numbers (Fig. 2 and kerr_capture.tex)
    def find(model, L, q=q1):
        return next(r for r in rate_rows if r["model"] == model and r["lambda"] == L and r["q"] == q)
    for L in ("1", "0", "inf"):
        s, p = find("sink", L), find("periodic", L)
        numbers[f"ratio_q1_sink_L{L}"] = {"value": s["ratio"], "error": s["ratio_rel_err"] * s["ratio"],
                                          "definition": f"F-/F+ at q = 1, sink, Lambda = {L}"}
        numbers[f"sink_vs_periodic_ratio_q1_L{L}"] = {
            "value": s["ratio"] / p["ratio"] - 1,
            "error": (s["ratio_rel_err"] + p["ratio_rel_err"]) * s["ratio"] / p["ratio"],
            "definition": f"(F-/F+)_sink / (F-/F+)_periodic - 1 at q = 1, Lambda = {L}"}
    sweep = [r for r in rate_rows if r["model"] == "sink" and "delta_F" in r]
    dmax = max(sweep, key=lambda r: abs(r["delta_F"]))
    numbers["max_abs_delta_F"] = {"value": abs(dmax["delta_F"]), "error": dmax["delta_F_err"],
                                  "at": {"q": dmax["q"], "lambda": dmax["lambda"]},
                                  "definition": "max over the sweep of |F(Lambda)/F(Lambda=1) - 1|"}
    c.write_csv("profiles.csv", profile_rows)
    c.write_csv("rates.csv", rate_rows)
    c.write_json("numbers.json", numbers)
    c.write_json("meta.json", c.meta(records=c.recorder.as_dicts(), seconds=c.recorder.total_seconds()))
    print(f"{NAME}: wrote {c.output} ({c.recorder.total_seconds():.0f} s)")


if __name__ == "__main__":
    main()
