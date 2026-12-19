"""Run the transport and energy convergence studies."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

from tidal_rate.config import load_grid_rules
from tidal_rate.runner import INF, Campaign

NAME = "validation"
HERE = Path(__file__).resolve().parent


def _load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def energy_checks(cfg, out: Path):
    """Energy quadrature (n nodes vs the largest) and truncation fractions per mass."""
    from tidal_rate.galaxy import rates
    from tidal_rate.galaxy.dehnen import DehnenGalaxy
    from tidal_rate.kerr.boundaries import KerrBoundary
    from tidal_rate.transport import sink
    from tidal_rate.transport.grid import Grid
    rules = load_grid_rules()
    e = cfg["energy"]
    G = DehnenGalaxy(1.0, 500.0, n_table=rules.galaxy["df_table"], nq=rules.galaxy["quadrature"])
    masses, nodes = e["masses"], e["nodes"]
    lines = ["# Energy quadrature and truncation", "",
             "Errors relative to the largest node count; Lambda = 0 exact slices and Lambda -> inf ODE.", "",
             "| M_bh | Lambda | n | Gamma_tot | Gamma_np | nested est (np) | lost np outer | lost np inner | inner limit |",
             "|---|---|---|---|---|---|---|---|---|"]
    for M in masses:
        kb = KerrBoundary(e["spin"], M)
        B = kb.loss_boundary(("lc", "cap"))
        sm = float(np.max(B.regions["lc"](np.linspace(-1, 1, 401))))
        px = {"isotropic": rates.isotropic_weight, "nonplunging": rates.band_weight(B, rules.half)}
        for lam in e["lambdas"]:
            res = {}
            for n in nodes:
                gr = rates.apocentre_grid(G, rates.scales(M), kb.mean_l2("lc").value, sm, n_nodes=n, proxies=px)
                vals = []
                for nd in gr.nodes:
                    r = sink.solve(Grid(B, nd.r0, nd.q, rules.half), lam)
                    vals.append([nd.weight * r.total, nd.weight * (r.total - float(np.sum(r.k * r.flux["cap"])))])
                v, err = rates.integrate(gr.u, np.array(vals))
                res[n] = (v, err, gr.info)
            ref = res[nodes[-1]][0]
            for n, (v, err, info) in res.items():
                t = info["truncated_fraction"]["nonplunging"]
                lines.append(f"| {M:.3g} | {'inf' if lam == INF else f'{lam:g}'} | {n} | {v[0]/ref[0]-1:+.1e} | "
                             f"{v[1]/ref[1]-1:+.1e} | {err[1]/v[1]:.1e} | {t['outer']:.1e} | {t['inner']:.1e} | "
                             f"{info['inner_limited_by']} |")
    out.mkdir(parents=True, exist_ok=True)
    (out / "report.md").write_text("\n".join(lines) + "\n")


def summary(root: Path) -> list[str]:
    """Count estimates that cover the reference error and values that meet the target."""
    import csv

    def table(path):
        with open(root / path, newline="") as fh:
            return list(csv.DictReader(fh))

    def line(name, rows, covers, label):
        miss = list(dict.fromkeys(label(r) for r in rows if r["meets_target"] != "True"))
        met = sum(r["meets_target"] == "True" for r in rows)
        return (f"- {name}: {covers} rows; target met in {met}/{len(rows)}"
                + (f" (missed: {'; '.join(miss)})" if miss else "") + ".")

    g = table("grid_rules_check/check.csv")
    p = table("periodic_convergence/rows.csv")
    space = sum(r["covers_space"] == "True" for r in p)
    phase = sum(r["covers_time"] == "True" for r in p)
    total = sum(float(r["est_total"]) >= abs(float(r["act_time"])) + abs(float(r["act_space"])) for r in p)
    return [
        "An estimate covers when it is at least the error against an extrapolated finer reference. "
        "Values that miss the accuracy target are reported with their estimates (`configs/grid_rules.toml`).", "",
        line("grid_rules_check", g, f"estimate covers in {sum(r['covers'] == 'True' for r in g)}/{len(g)}",
             lambda r: f"{r['case']} q={float(r['q']):g}"),
        line("periodic_convergence", p,
             f"space estimate covers in {space}/{len(p)}, time in {phase}/{len(p)}, total in {total}/{len(p)}",
             lambda r: r["case"]),
    ]


def main(argv=None):
    c = Campaign(NAME, Path(__file__), argv, __doc__.splitlines()[0])
    root = c.output
    studies = {
        "sink_convergence": lambda d: _load("sink_convergence").main(["--output", str(d)]),
        "grid_rules_check": lambda d: _load("grid_rules_check").main(["--output", str(d)]),
        "periodic_convergence": lambda d: _load("periodic_convergence").main(["--output", str(d)]),
        "energy_checks": lambda d: energy_checks(c.config, d),
    }
    for name, run in studies.items():
        with c.recorder.solve("validation_study", name):
            run(root / name)
        c.check_unchanged()
    links = "\n".join(f"- [{n}]({n}/report.md)" if (root / n / "report.md").exists() else
                      f"- [{n}]({n}/check.md)" for n in studies)
    (root / "report.md").write_text("# Validation report\n\n" + links + "\n\n"
                                    + "\n".join(summary(root)) + "\n")
    c.write_json("meta.json", c.meta(records=c.recorder.as_dicts()))
    print(f"{NAME}: {c.recorder.total_seconds():.0f} s")


if __name__ == "__main__":
    main()
