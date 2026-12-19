"""Fig. 4. Nonplunging rates per year. The paired spin comparison has its own mass grid.

curves.csv: Gamma_tot, Gamma_np and its hemispheres; H_np = Gamma_np_minus/Gamma_np_plus.
nodes.csv: energy nodes (apocentre ra, R0, q) and rate integrands.
spin_match.csv: sink Gamma_np at (a = 0.99, Lambda -> inf) and (a = 0.75, Lambda = 1).
Errors are relative.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from tidal_rate.config import load_grid_rules
from tidal_rate.galaxy import rates
from tidal_rate.galaxy.dehnen import DehnenGalaxy
from tidal_rate.kerr.boundaries import KerrBoundary, hills_thresholds
from tidal_rate.runner import INF, Campaign, timed_periodic, timed_sink
from tidal_rate.timing import Recorder

NAME = "hills_galaxy"
_GALAXY = {}


def galaxy(cfg):
    key = (cfg["gamma"], cfg["mu_gal"])
    if key not in _GALAXY:
        rules = load_grid_rules()
        _GALAXY[key] = DehnenGalaxy(cfg["gamma"], cfg["mu_gal"], n_table=rules.galaxy["df_table"],
                                    nq=rules.galaxy["quadrature"])
    return _GALAXY[key]


def lam_label(lam):
    return "inf" if lam == INF else f"{lam:g}"


def setup(cfg, spin, mbh, n_nodes):
    """Boundary and energy grid for one (spin, M_bh); None above the Hills mass."""
    rules = load_grid_rules()
    kb = KerrBoundary(spin, mbh)
    if kb.interval is None:
        return None
    B = kb.loss_boundary(("lc", "cap"))
    shape_max = float(np.max(B.regions["lc"](np.linspace(-1, 1, 401))))
    grid = rates.apocentre_grid(
        galaxy(cfg), rates.scales(mbh), kb.mean_l2("lc").value, shape_max, n_nodes=n_nodes,
        rlc_max=rules.energy["rlc_max"], weight_cutoff=rules.energy["weight_cutoff"],
        proxies={"isotropic": rates.isotropic_weight, "nonplunging": rates.band_weight(B, rules.half)})
    return B, grid


def observe(res):
    """Per-node angle-integrated observables of a sink or periodic result."""
    x = 0.5 * (res.x_faces[1:] + res.x_faces[:-1])
    npf = res.k * (res.flux["lc"] - res.flux["cap"])
    return np.array([res.total, npf.sum(), npf[x < 0].sum(), npf[x > 0].sum()])


QUANTITIES = ("Gamma_tot", "Gamma_np", "Gamma_np_minus", "Gamma_np_plus")


def curve_point(c, cfg, spin, mbh, lams, model, n_nodes):
    """Integrated rates and errors for one mass (all requested Lambdas, one model)."""
    rules = load_grid_rules()
    pol = rules.errors
    tag = f"{model}_a{spin:g}_M{mbh:.4g}"
    with c.recorder.solve("galaxy_setup", tag, n_nodes=n_nodes):
        out = setup(cfg, spin, mbh, n_nodes)
    if out is None:
        return [], []
    B, grid = out
    rows, node_rows = [], []
    w_simpson = _simpson_weights(grid.u)
    for lam in lams:
        L = lam_label(lam)
        vals, errs = [], []
        for k, nd in enumerate(grid.nodes):
            case = f"{tag}_L{L}_n{k:02d}"
            if model == "sink":
                prod = observe(timed_sink(c, case, B, nd.r0, nd.q, lam))
                err = np.zeros(4)
                if lam not in (0.0, INF):
                    half = observe(timed_sink(c, case + "_half", B, nd.r0, nd.q, lam, level="half"))
                    from tidal_rate.transport.grid import Grid
                    p = pol.order_for(Grid(B, nd.r0, nd.q, rules.production).ds_min, nd.q)
                    err = pol.estimate(prod, half, p)
            else:
                res = timed_periodic(c, case, B, nd.r0, nd.q, lam)
                prod = observe(res)
                hs = observe(timed_periodic(c, case + "_hs", B, nd.r0, nd.q, lam, level="half"))
                ht = observe(timed_periodic(c, case + "_ht", B, nd.r0, nd.q, lam, time_level="half"))
                p = pol.order_for(res.diagnostics["ds_min"], nd.q)
                err = pol.estimate(prod, hs, p) + pol.estimate(prod, ht, rules.time_order)
            vals.append(nd.weight * prod)
            errs.append(nd.weight * err)
            node_rows.append({"spin": spin, "mbh": mbh, "lambda": L, "model": model, "node": k,
                              "ra": nd.ra, "energy": nd.energy, "r0": nd.r0, "q": nd.q,
                              **{f"d{qn}_dlnra": v for qn, v in zip(QUANTITIES, nd.weight * prod)}})
        vals, errs = np.array(vals), np.array(errs)
        integral, quad_err = rates.integrate(grid.u, vals)
        space_err = np.abs(w_simpson) @ errs
        trunc = grid.info["truncated_fraction"]
        trunc_rel = np.array([sum(trunc["isotropic"].values())] + [sum(trunc["nonplunging"].values())] * 3)
        row = {"spin": spin, "mbh": mbh, "lambda": L, "model": model, "n_nodes": n_nodes,
               "ra_min": grid.info["ra_min"], "ra_max": grid.info["ra_max"],
               "inner_limited_by": grid.info["inner_limited_by"],
               "q_min": grid.info["q_range"][0], "x_cross": B.kinks[0] if B.kinks else -1.0}
        for i, qn in enumerate(QUANTITIES):
            v = integral[i]
            row[qn] = v
            row[f"{qn}_rel_err"] = (quad_err[i] + space_err[i]) / abs(v) + trunc_rel[i] if v else 0.0
        m, pl = integral[2], integral[3]
        row["H_np"] = m / pl if pl > 0 else 0.0
        row["H_np_rel_err"] = row["Gamma_np_minus_rel_err"] + row["Gamma_np_plus_rel_err"] if m > 0 else 0.0
        rows.append(row)
    return rows, node_rows


def _simpson_weights(u):
    n = len(u)
    w = np.ones(n)
    w[1:-1:2], w[2:-1:2] = 4, 2
    return w * (u[1] - u[0]) / 3


def _work(args):
    """Process-pool worker: one (spin, mass, model)."""
    cfg, spin, mbh, lams, model, n_nodes = args
    c = SimpleNamespace(recorder=Recorder(NAME))
    rows, node_rows = curve_point(c, cfg, spin, mbh, lams, model, n_nodes)
    return rows, node_rows, c.recorder.as_dicts()


def tasks(cfg):
    rules = load_grid_rules()
    out = []
    for curve in cfg["curves"].values():
        for m in curve["masses"]:
            out.append((curve["spin"], m, curve["lambdas"], "sink", rules.energy["n_nodes"]))
    for m in cfg["periodic"]["masses"]:
        out.append((cfg["curves"]["a099"]["spin"], m, cfg["periodic"]["lambdas"], "periodic", cfg["periodic"]["n_nodes"]))
    return out


def comparison_tasks(cfg):
    """Reuse the figure solves at shared masses. Only solve missing pairs."""
    n = load_grid_rules().energy["n_nodes"]
    scheduled = {(a, m, lam) for a, m, lams, model, _ in tasks(cfg) if model == "sink" for lam in lams}
    return [(a, m, [lam], "sink", n) for m in cfg["numbers"]["match_masses"]
            for a, lam in ((0.99, INF), (0.75, 1.0)) if (a, m, lam) not in scheduled]


def spin_match(rows, masses):
    """Compare the two sink rates at each requested mass, without interpolation."""
    rates_by_key = {(r["spin"], r["lambda"], r["mbh"]): r for r in rows if r["model"] == "sink"}
    pairs = []
    for m in masses:
        high = rates_by_key[0.99, "inf", m]
        low = rates_by_key[0.75, "1", m]
        ratio = high["Gamma_np"] / low["Gamma_np"]
        pairs.append({"mbh": m, "Gamma_np_a099_Linf": high["Gamma_np"], "Gamma_np_a075_L1": low["Gamma_np"],
                      "ratio_minus_one": ratio - 1,
                      "error": ratio * (high["Gamma_np_rel_err"] + low["Gamma_np_rel_err"])})
    peak = max(pairs, key=lambda r: abs(r["ratio_minus_one"]))
    summary = {"value": abs(peak["ratio_minus_one"]), "masses": masses, "at_mass": peak["mbh"],
               "error": peak["error"], "error_basis": "ratio times summed relative rate errors at the sampled peak",
               "definition": "max |Gamma_np(0.99, inf)/Gamma_np(0.75, 1) - 1| on the paired sink mass grid"}
    return pairs, summary


def main(argv=None):
    c = Campaign(NAME, Path(__file__), argv, __doc__.splitlines()[0],
                 options={"--workers": {"type": int, "default": 1, "help": "worker processes"}})
    workers = c.args.workers
    cfg = c.config
    with c.recorder.solve("galaxy_df", "dehnen_table"):
        galaxy(cfg)
    work = [(cfg, *t) for t in tasks(cfg)]
    n_figure = len(work)
    work.extend((cfg, *t) for t in comparison_tasks(cfg))
    curve_rows, node_rows, records = [], [], []
    if workers > 1:
        with ProcessPoolExecutor(workers) as ex:
            results = list(ex.map(_work, work))
    else:
        results = [_work(w) for w in work]
    extra_rows = []
    for i, (rows, nrows, recs) in enumerate(results):
        records.extend(recs)
        if i < n_figure:
            curve_rows.extend(rows)
            node_rows.extend(nrows)
        else:
            extra_rows.extend(rows)

    th = {a: hills_thresholds(a) for a in (0.0, 0.75, 0.99)}
    numbers = {"M_hills_a099": th[0.99].mass_hills, "M_polar_a099": th[0.99].mass_polar}
    pairs, numbers["match_a099_Linf_vs_a075_L1"] = spin_match(curve_rows + extra_rows, cfg["numbers"]["match_masses"])
    c.write_csv("spin_match.csv", pairs)
    c.write_csv("curves.csv", curve_rows)
    c.write_csv("nodes.csv", node_rows)
    c.write_json("numbers.json", numbers)
    c.write_json("meta.json", c.meta(records=records, seconds=sum(r["seconds"] for r in records),
                                     workers=workers))
    print(f"{NAME}: wrote {c.output}")


if __name__ == "__main__":
    main()
