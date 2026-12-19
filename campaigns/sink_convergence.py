"""Check sink convergence against exact slices, the monopole ODE or successive refinements."""
from __future__ import annotations

import argparse
import csv
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from tidal_rate.kerr.boundaries import KerrBoundary
from tidal_rate.transport import sink
from tidal_rate.transport.grid import Grid, GridSpec

REPO = Path(__file__).resolve().parents[1]
INF = float("inf")

BASE = GridSpec(c=0.4, ds_floor=0.02, growth=1.3, ds_max=1.0, pad=4, n_x=32, quad=16,
                rmin_factor=1e-7, cut_cell="linear")


def cases(quick=False):
    capture = KerrBoundary.capture_only(0.99)
    hills = KerrBoundary(0.99, 8e7).loss_boundary(("lc", "cap"))
    island = KerrBoundary(0.99, 5.7e8).loss_boundary(("lc", "cap"))
    out = []
    for q in ((1e-2, 1.0) if quick else (1e-4, 1e-2, 1.0, 1e2, 1e4)):
        for lam in (0.0, 1.0, INF):
            out.append(("kerr_capture", capture, 1e-5, q, lam))
    for q in ((1.0,) if quick else (1e-2, 1.0, 1e2)):
        out.append(("hills_8e7", hills, 1e-6, q, 1.0))
        out.append(("hills_8e7", hills, 1e-6, q, INF))
    for q in ((1.0,) if quick else (1e-2, 1.0)):
        out.append(("island_5.7e8", island, 1e-6, q, 1.0))
        out.append(("island_5.7e8", island, 1e-6, q, INF))
    for q in (() if quick else (1e-6, 1e-8, 1e-10)):
        out.append(("deep_8e7", hills, 0.02, q, 1.0))
    return out


def coarsen(profile_fine, g_fine, g_coarse):
    """Cell averages of a fine profile on the (nested) coarse angular cells."""
    cum = np.r_[0.0, np.cumsum(g_fine.k * profile_fine)]
    idx = np.searchsorted(g_fine.x_faces, g_coarse.x_faces)
    return np.diff(cum[idx]) / g_coarse.k


def observables(res):
    obs = {"total": res.total, "ratio": res.ratio}
    if "cap" in res.flux:
        obs["np_fraction"] = 1 - float(np.sum(res.k * res.flux["cap"])) / res.total
    return obs


def run_case(name, boundary, r0, q, lam, levels):
    rows, grids, results, refs = [], [], [], []
    for lev in levels:
        g = Grid(boundary, r0, q, BASE.refined(lev))
        t0 = time.perf_counter()
        r = sink.solve(g, lam, "fv")
        dt = time.perf_counter() - t0
        ref = sink.solve(g, lam) if lam in (0.0, INF) else None
        grids.append(g); results.append(r); refs.append(ref)
        rows.append({"case": name, "r0": r0, "q": q, "lam": lam, "level": lev, "nr": g.nr, "nx": g.nx,
                     "unknowns": r.diagnostics["unknowns"], "seconds": dt, "ds_min": g.ds_min,
                     "f_min": r.diagnostics["f_min"],
                     "balance": r.diagnostics["supply_minus_loss_relative"], **observables(r)})
    # errors
    for n, row in enumerate(rows):
        if refs[n] is not None:
            ref = refs[n]
            for k, v in observables(ref).items():
                row[f"err_{k}"] = row[k] / v - 1
            row["err_profile"] = float(np.abs(results[n].profile - ref.profile).max())
    if lam not in (0.0, INF) and len(rows) >= 3:
        fine = len(rows) - 1
        for k in observables(results[-1]):
            x = np.array([row[k] for row in rows])
            d1, d2 = abs(x[-3] - x[-2]), abs(x[-2] - x[-1])
            p = float(np.clip(np.log2(d1 / d2), 1.0, 3.0)) if d2 > 0 and d1 > 0 else 2.0
            rows[fine][f"order_{k}"] = float(np.log2(d1 / d2)) if d2 > 0 and d1 > 0 else np.nan
            rows[fine][f"est_{k}"] = d2 / (2**p - 1) / abs(x[-1])
        # profile: coarsen the two finest onto the coarser of the pair
        pf = coarsen(results[-1].profile, grids[-1], grids[-2])
        pm = coarsen(results[-2].profile, grids[-2], grids[-3])
        pf2 = coarsen(results[-1].profile, grids[-1], grids[-3])
        d1 = np.abs(pm - coarsen(results[-3].profile, grids[-3], grids[-3])).max()
        d2 = np.abs(pf2 - pm).max()
        p = float(np.clip(np.log2(d1 / d2), 1.0, 3.0)) if d2 > 0 else 2.0
        rows[fine]["order_profile"] = float(np.log2(d1 / d2)) if d2 > 0 else np.nan
        rows[fine]["est_profile"] = float(np.abs(pf - results[-2].profile).max() / (2**p - 1))
    return rows


def report(rows, path):
    lines = ["# Sink convergence study", "",
             f"Base grid: `{asdict(BASE)}`; level l halves every cell (c, ds_floor, ds_max / 2^l, growth^(1/2^l), angular cells x 2^l).",
             "", "Errors: `err_*` against exact references (Lambda = 0 exact slices, Lambda = inf monopole ODE); "
             "`est_*` Richardson estimate for the finest level from the measured order `order_*` (Lambda = 1).",
             "Totals and ratios are relative; profile errors are absolute (unit-mean profile).", ""]
    key = lambda r: (r["case"], r["r0"], r["q"], str(r["lam"]))
    groups = {}
    for r in rows:
        groups.setdefault(key(r), []).append(r)
    for (case, r0, q, lam), rs in groups.items():
        lines.append(f"## {case}, R0 = {r0:g}, q = {q:g}, Lambda = {lam}")
        lines.append("")
        cols = ["level", "nr", "nx", "unknowns", "seconds", "total", "ratio"]
        errs = [c for c in rs[0] if c.startswith("err_")] or []
        ests = sorted({c for r in rs for c in r if c.startswith(("est_", "order_"))})
        header = cols + errs + ests + ["f_min"]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("|" + "---|" * len(header))
        for r in rs:
            cells = []
            for c in header:
                v = r.get(c, "")
                if isinstance(v, float):
                    v = f"{v:.3g}" if c in ("seconds",) else f"{v:.4g}" if c.startswith("order") else f"{v:.3e}"
                cells.append(str(v))
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
    path.write_text("\n".join(lines) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output", type=Path, default=REPO / "cache/sink_convergence")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    levels = (0, 1, 2) if args.quick else (0, 1, 2, 3)
    rows = []
    for spec in cases(args.quick):
        t0 = time.perf_counter()
        rows.extend(run_case(*spec, levels))
        print(f"{spec[0]} q={spec[3]:g} lam={spec[4]}: {time.perf_counter() - t0:.1f} s", flush=True)
    fields = sorted({k for r in rows for k in r}, key=lambda k: (k not in rows[0], k))
    with open(args.output / "rows.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fields)
        w.writeheader()
        w.writerows(rows)
    report(rows, args.output / "report.md")
    print("wrote", args.output)


if __name__ == "__main__":
    main()
