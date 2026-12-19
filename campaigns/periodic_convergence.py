"""Check space and phase-step errors separately against extrapolated finer solutions."""
from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path

import numpy as np

from tidal_rate.config import load_grid_rules
from tidal_rate.kerr.boundaries import KerrBoundary
from tidal_rate.transport import dipole, periodic
from tidal_rate.transport.grid import Grid

REPO = Path(__file__).resolve().parents[1]
INF = float("inf")


def observe(res):
    out = {"total": res.total, "ratio": res.ratio}
    if "cap" in res.flux:
        out["np_fraction"] = 1 - float(np.sum(res.k * res.flux["cap"])) / res.total
    return out


def time_grids(prod, quick):
    grids = [prod.coarsened(2), prod.coarsened(1), prod, prod.refined(1)]
    if not quick:
        grids.append(prod.refined(2))
    return grids


def check(rows, label, values_by_N, n0, X_half, X_fine, p_space, rules, extra):
    X_prod = values_by_N[n0]
    pol = rules.errors
    Ns = sorted(values_by_N)
    for key in X_prod:
        x = np.array([values_by_N[n][key] for n in Ns])
        d = np.abs(np.diff(x))
        order_t = float(np.log2(d[-2] / d[-1])) if d[-1] > 0 and d[-2] > 0 else float("nan")
        ref_t = x[-1] + (x[-1] - x[-2])                     # p = 1 extrapolation
        xt, xt_half = values_by_N[n0][key], values_by_N[n0 // 2][key]
        scale = abs(xt) if xt else 1.0
        est_t = float(pol.estimate(xt, xt_half, rules.time_order)) / scale
        act_t = abs(xt - ref_t) / scale
        ref_s = X_fine[key] + (X_fine[key] - X_prod[key]) / (2**p_space - 1)
        est_s = float(pol.estimate(X_prod[key], X_half[key], p_space)) / scale
        act_s = abs(X_prod[key] - ref_s) / scale
        rows.append({"case": label, "quantity": key, "n_steps": n0, "value": xt, "order_time": order_t,
                     "est_time": est_t, "act_time": act_t, "covers_time": est_t >= act_t,
                     "p_space": p_space, "est_space": est_s, "act_space": act_s,
                     "covers_space": est_s >= act_s, "est_total": est_t + est_s,
                     "meets_target": est_t + est_s <= pol.target_relative, **extra})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", type=Path, default=REPO / "cache/periodic_convergence")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    rules = load_grid_rules()
    capture = KerrBoundary.capture_only(0.99)
    hills = KerrBoundary(0.99, 8e7).loss_boundary(("lc", "cap"))
    island = KerrBoundary(0.99, 5.7e8).loss_boundary(("lc", "cap"))
    cases = [("kerr_capture", capture, 1e-5, 1.0, lam) for lam in (0.0, 1.0, INF)]
    if not args.quick:
        cases += [("kerr_capture", capture, 1e-5, q, 1.0) for q in (1e-2, 1e2)]
        cases += [("hills_8e7", hills, 1e-6, q, lam) for q in (1e-2, 1.0) for lam in (1.0, INF)]
        cases += [("island_5.7e8", island, 1e-6, 1e-2, 1.0)]
        cases += [("deep_8e7", hills, 0.02, q, 1.0) for q in (1e-6, 1e-8)]
    rows = []
    for name, b, r0, q, lam in cases:
        t0 = time.perf_counter()
        gp, gh, gf = (Grid(b, r0, q, s) for s in (rules.production, rules.half, rules.production.refined(1)))
        by_N, secs = {}, {}
        prod, _ = rules.time_for(lam)
        for ts in time_grids(prod, args.quick):
            n = ts.n
            res = periodic.solve(gp, lam, ts)
            by_N[n], secs[n] = observe(res), res.diagnostics["seconds"]
            if n == prod.n:
                its = res.diagnostics["gmres_iterations"]
                fpost = res.diagnostics["f_post_min"]
        Xh = observe(periodic.solve(gh, lam, prod))
        Xf = observe(periodic.solve(gf, lam, prod))
        check(rows, f"{name} R0={r0:g} q={q:g} Lambda={lam}", by_N, prod.n, Xh, Xf,
              rules.order(gp), rules,
              {"unknowns": gp.nr * (1 if lam == INF else gp.nx), "seconds_production": secs[prod.n],
               "gmres_iterations": its, "f_post_min": fpost})
        print(f"{name} q={q:g} lam={lam}: {time.perf_counter() - t0:.0f} s", flush=True)

    # dipole: periodic tangent on the dipole grids
    qs = (1e-4, 1e-2, 1.0, 30.0) if args.quick else (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 30.0, 1e2, 1e4)
    for lam in (0.0, 1.0):
        for q in qs:
            t0 = time.perf_counter()
            prod = rules.time_1d

            def A_of(spec, ts):
                F, A, _ = dipole.periodic_tangent(q, 1e-6, lam, spec, ts)
                return {"A_phase": A, "F_phase": F}
            by_N = {ts.n: A_of(rules.dipole, ts) for ts in time_grids(prod, args.quick)}
            Xh, Xf = A_of(rules.dipole_half, prod), A_of(rules.dipole.refined(1), prod)
            g = dipole.spherical_grid(1e-6, q, rules.dipole)
            Fs, As = dipole.sink_response(q, 1e-6, lam)
            check(rows, f"dipole q={q:g} Lambda={lam}", by_N, prod.n, Xh, Xf, rules.order(g), rules,
                  {"A_sink": As, "F_sink": Fs, "unknowns": g.nr,
                   "seconds_production": time.perf_counter() - t0})
            print(f"dipole q={q:g} lam={lam}: {time.perf_counter() - t0:.1f} s", flush=True)

    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(args.output / "rows.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fields)
        w.writeheader(); w.writerows(rows)
    lines = ["# Periodic convergence and rules check", "",
             f"Space: production grid of `configs/grid_rules.toml` (dipole: its dipole grid). "
             "N is the production step count for each case (pair N/2). Estimates use the production safety factors. "
             "Reference errors use extrapolated finer solutions. All errors relative.", "",
             "| case | quantity | N | value | order (time) | est time | act time | est space | act space | covers | est total | meets 1e-3 | unknowns | s |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['case']} | {r['quantity']} | {r['n_steps']} | {r['value']:.6g} | {r['order_time']:.2f} | "
                     f"{r['est_time']:.1e} | {r['act_time']:.1e} | {r['est_space']:.1e} | {r['act_space']:.1e} | "
                     f"{r['covers_time'] and r['covers_space']} | {r['est_total']:.1e} | {r['meets_target']} | "
                     f"{r['unknowns']} | {r['seconds_production']:.1f} |")
    (args.output / "report.md").write_text("\n".join(lines) + "\n")
    print("wrote", args.output)


if __name__ == "__main__":
    main()
