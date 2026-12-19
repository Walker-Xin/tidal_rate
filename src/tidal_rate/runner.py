"""Campaign arguments, output files and timed solves."""
from __future__ import annotations

import argparse
import json
import tomllib
from pathlib import Path

import numpy as np

from . import provenance
from .timing import Recorder

REPO = provenance.REPO
RESULTS = REPO / "results"


class Campaign:
    def __init__(self, name: str, script: Path, argv=None, description: str = "", config_name: str | None = None,
                 options: dict | None = None):
        """``options`` maps extra command-line flags to ``argparse.add_argument`` keyword arguments."""
        ap = argparse.ArgumentParser(description=description)
        ap.add_argument("--config", type=Path, default=REPO / "configs" / f"{config_name or name}.toml")
        ap.add_argument("--output", type=Path, default=None, help="output directory (default results/<name>/)")
        for flag, kwargs in (options or {}).items():
            ap.add_argument(flag, **kwargs)
        self.args = ap.parse_args(argv)
        self.name, self.script = name, Path(script)
        self.config_path = self.args.config.resolve()
        self._meta = provenance.meta(self.name, self.script, self.config_path)
        self.config = tomllib.loads(self.config_path.read_text())
        self.recorder = Recorder(name)
        self.output = self.args.output or RESULTS / name
        self.output.mkdir(parents=True, exist_ok=True)

    def check_unchanged(self):
        if (provenance.code_hash(self.script) != self._meta["code_hash"] or
                provenance.config_hash(self.config_path) != self._meta["config_hash"]):
            raise RuntimeError("Campaign source or configuration changed during the run")

    def meta(self, **extra):
        self.check_unchanged()
        return {**self._meta, **extra}

    def write_json(self, name: str, obj):
        self.check_unchanged()
        path = self.output / name
        tmp = path.with_suffix(path.suffix + ".tmp")
        tmp.write_text(json.dumps(obj, indent=1, default=_jsonable, allow_nan=False) + "\n")
        tmp.replace(path)
        return path

    def write_csv(self, name: str, rows: list[dict]):
        import csv
        self.check_unchanged()
        path = self.output / name
        fields = list(dict.fromkeys(k for r in rows for k in r))
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fields)
            w.writeheader()
            for r in rows:
                w.writerow({k: _cell(v) for k, v in r.items()})
        return path


def _jsonable(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if isinstance(v, Path):
        return str(v)
    raise TypeError(f"not JSON serialisable: {type(v)}")


def _cell(v):
    # np.float64 subclasses float and its repr is "np.float64(...)" under NumPy 2: convert first
    if isinstance(v, (float, np.floating)):
        return repr(float(v))
    if isinstance(v, np.integer):
        return int(v)
    return v


# ------------------------------------------------------------- solve wrappers

INF = float("inf")


def grid_spec(level: str, rules=None):
    """'production', 'half' or 'dipole', 'dipole_half' from configs/grid_rules.toml."""
    from .config import load_grid_rules
    rules = rules or load_grid_rules()
    return {"production": rules.production, "half": rules.half,
            "dipole": rules.dipole, "dipole_half": rules.dipole_half}[level]


def sink_kind(lam: float, method: str = "auto") -> str:
    if method == "fv":
        return "sink_fv1d" if lam == INF else "sink_fv"
    return "sink_analytic" if lam == 0 else "sink_ode" if lam == INF else "sink_fv"


def timed_sink(campaign: "Campaign", case: str, boundary, r0: float, q: float, lam: float,
               level: str = "production", method: str = "auto"):
    from .transport import sink
    from .transport.grid import Grid
    with campaign.recorder.solve(sink_kind(lam, method), case, q=q, r0=r0, lam=lam, level=level) as rec:
        g = Grid(boundary, r0, q, grid_spec(level))
        res = sink.solve(g, lam, method)
        Recorder.fill(rec, {"unknowns": g.nr * (1 if lam in (0.0, INF) else g.nx), **res.diagnostics})
    return res


def timed_periodic(campaign: "Campaign", case: str, boundary, r0: float, q: float, lam: float,
                   level: str = "production", time_level: str = "production"):
    from .config import load_grid_rules
    from .transport import periodic
    from .transport.grid import Grid
    rules = load_grid_rules()
    prod_t, half_t = rules.time_for(lam)
    ts = prod_t if time_level == "production" else half_t
    kind = "periodic_1d" if lam == INF else "periodic_2d"
    with campaign.recorder.solve(kind, case, q=q, r0=r0, lam=lam, level=level, time=time_level) as rec:
        g = Grid(boundary, r0, q, grid_spec(level, rules))
        res = periodic.solve(g, lam, ts)
        Recorder.fill(rec, res.diagnostics)
    return res
