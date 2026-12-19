"""Grid rules and error policy loaded from ``configs/grid_rules.toml``."""
from __future__ import annotations

import tomllib
from dataclasses import dataclass, fields
from pathlib import Path

import numpy as np

from .transport.grid import GridSpec
from .transport.periodic import TimeSpec

REPO = Path(__file__).resolve().parents[2]
CONFIGS = REPO / "configs"


@dataclass(frozen=True)
class ErrorPolicy:
    """Richardson error estimates from a production / half-resolution pair."""
    order: float
    empty_cone_order: float
    empty_cone_ratio: float
    safety: float
    empty_cone_safety: float
    target_relative: float
    target_profile: float

    def order_for(self, ds_min: float, q: float) -> float:
        """Convergence order: 2 normally, 1 in the empty-cone regime ds_min > ratio * sqrt(q)."""
        return self.empty_cone_order if ds_min > self.empty_cone_ratio * np.sqrt(q) else self.order

    def estimate(self, production, half, order: float):
        """safety * |X_prod - X_half| / (2^p - 1); works elementwise on arrays.

        The empty-cone order gets the larger empty-cone safety factor.
        """
        diff = np.abs(np.asarray(production, dtype=float) - np.asarray(half, dtype=float))
        safety = self.empty_cone_safety if order == self.empty_cone_order else self.safety
        return safety * diff / (2.0**order - 1.0)


@dataclass(frozen=True)
class GridRules:
    """Grids and phase steps. Errors: spatial pair (production, half) at fixed time steps with the
    regime's spatial order; time pair (time, time_half) at fixed space with ``time_order``."""
    production: GridSpec
    half: GridSpec
    errors: ErrorPolicy
    path: Path
    time: TimeSpec
    time_half: TimeSpec
    time_order: float
    time_1d: TimeSpec
    time_1d_half: TimeSpec
    dipole: GridSpec
    dipole_half: GridSpec
    energy: dict
    galaxy: dict

    def time_for(self, lam: float, one_dimensional: bool = False) -> tuple[TimeSpec, TimeSpec]:
        """(production, half) phase steps: 1D problems (Lambda -> inf, dipole tangent) use n_1d."""
        if one_dimensional or lam == float("inf"):
            return self.time_1d, self.time_1d_half
        return self.time, self.time_half

    def order(self, grid) -> float:
        """Order to use for a grid built from ``production`` (needs its ds_min and q)."""
        return self.errors.order_for(grid.ds_min, grid.q)


def load_grid_rules(path: Path = CONFIGS / "grid_rules.toml") -> GridRules:
    raw = tomllib.loads(Path(path).read_text())
    names = {f.name for f in fields(GridSpec)}
    unknown = set(raw["production"]) - names
    if unknown:
        raise ValueError(f"unknown grid fields in {path}: {sorted(unknown)}")
    production = GridSpec(**raw["production"])
    half = production.coarsened(raw["half"]["coarsen_levels"])
    t = raw["time"]
    time = TimeSpec(n=t["n"], levels=t["levels"], repeats=t["repeats"])
    dipole = production.refined(raw["dipole"]["refine"])
    return GridRules(production, half, ErrorPolicy(**raw["errors"]), Path(path),
                     time, time.coarsened(1), float(t["order"]),
                     TimeSpec(n=t["n_1d"], levels=0, repeats=1), TimeSpec(n=t["n_1d"] // 2, levels=0, repeats=1),
                     dipole, dipole.coarsened(raw["half"]["coarsen_levels"]),
                     dict(raw["energy"]), dict(raw["galaxy"]))
