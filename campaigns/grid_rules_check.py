"""Compare production error estimates with Richardson-extrapolated finer solutions."""
from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path

import numpy as np

from tidal_rate.config import load_grid_rules
from tidal_rate.kerr.boundaries import KerrBoundary
from tidal_rate.transport import sink
from tidal_rate.transport.grid import Grid

REPO = Path(__file__).resolve().parents[1]


def coarsen(profile, g_fine, g_coarse):
    cum = np.r_[0.0, np.cumsum(g_fine.k * profile)]
    return np.diff(cum[np.searchsorted(g_fine.x_faces, g_coarse.x_faces)]) / g_coarse.k


def observe(res):
    out = {"total": res.total, "ratio": res.ratio}
    if "cap" in res.flux:
        out["np_fraction"] = 1 - float(np.sum(res.k * res.flux["cap"])) / res.total
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", type=Path, default=REPO / "cache/grid_rules_check")
    args = ap.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    rules = load_grid_rules()
    pol = rules.errors
    capture = KerrBoundary.capture_only(0.99)
    hills = KerrBoundary(0.99, 8e7).loss_boundary(("lc", "cap"))
    island = KerrBoundary(0.99, 5.7e8).loss_boundary(("lc", "cap"))
    cases = ([("kerr_capture", capture, 1e-5, q) for q in (1e-4, 1e-2, 1.0, 1e2, 1e4)]
             + [("hills_8e7", hills, 1e-6, q) for q in (1e-2, 1.0)]
             + [("island_5.7e8", island, 1e-6, 1e-2)]
             + [("deep_8e7", hills, 0.02, q) for q in (1e-6, 1e-8, 1e-10)])
    rows = []
    for name, b, r0, q in cases:
        t0 = time.perf_counter()
        gh, gp, gf = (Grid(b, r0, q, s) for s in (rules.half, rules.production, rules.production.refined(1)))
        rh, rp, rf = (sink.solve(g, 1.0, "fv") for g in (gh, gp, gf))
        p = rules.order(gp)
        oh, op, of = observe(rh), observe(rp), observe(rf)
        prof_h = coarsen(rp.profile, gp, gh), rh.profile         # compare on half cells
        prof_f = coarsen(rf.profile, gf, gp)
        for key in list(op) + ["profile"]:
            if key == "profile":
                est = float(np.max(pol.estimate(*prof_h, p)))
                ref = prof_f + (prof_f - rp.profile) / (2**p - 1)
                actual = float(np.max(np.abs(rp.profile - ref)))
                target = pol.target_profile
                value = float("nan")
            else:
                scale = abs(op[key]) if op[key] != 0 else 1.0
                est = float(pol.estimate(op[key], oh[key], p)) / scale
                ref = of[key] + (of[key] - op[key]) / (2**p - 1)
                actual = abs(op[key] - ref) / scale
                target = pol.target_relative
                value = op[key]
            rows.append({"case": name, "r0": r0, "q": q, "order": p, "quantity": key, "value": value,
                         "estimate": est, "actual": actual, "covers": est >= actual,
                         "meets_target": est <= target, "unknowns": gp.nr * gp.nx,
                         "seconds_production": rp.diagnostics["seconds"]})
        print(f"{name} q={q:g}: {time.perf_counter() - t0:.1f} s", flush=True)
    with open(args.output / "check.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader(); w.writerows(rows)
    lines = ["# Grid rules check", "", f"Rules: `{rules.path.relative_to(REPO)}`.",
             "Estimate = policy estimate from the production/half pair (relative for totals, ratios, "
             "fractions; absolute max for profiles). Actual = production error against the "
             "extrapolated one-level-finer reference.", "",
             "| case | q | order | quantity | value | estimate | actual | covers | meets target | unknowns | s |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['case']} | {r['q']:g} | {r['order']:g} | {r['quantity']} | {r['value']:.6g} | "
                     f"{r['estimate']:.2e} | {r['actual']:.2e} | {r['covers']} | {r['meets_target']} | "
                     f"{r['unknowns']} | {r['seconds_production']:.2f} |")
    (args.output / "check.md").write_text("\n".join(lines) + "\n")
    print("wrote", args.output)


if __name__ == "__main__":
    main()
