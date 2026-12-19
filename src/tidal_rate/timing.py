"""Solve timings and process peak resident memory."""
from __future__ import annotations

import resource
import sys
import time
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field


def peak_rss_mb() -> float:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 2**20 if sys.platform == "darwin" else rss / 2**10    # bytes on macOS, KiB on Linux


@dataclass
class SolveRecord:
    campaign: str
    kind: str                 # e.g. sink_fv, sink_ode, sink_analytic, periodic_2d, periodic_1d, dipole, galaxy_setup
    case: str
    seconds: float = 0.0
    unknowns: int = 0
    lu_fill: int = 0
    gmres_iterations: int = 0
    phase_steps: int = 0
    peak_rss_mb: float = 0.0
    extra: dict = field(default_factory=dict)


class Recorder:
    def __init__(self, campaign: str):
        self.campaign = campaign
        self.records: list[SolveRecord] = []

    @contextmanager
    def solve(self, kind: str, case: str, **extra):
        # Infinite mixing is a model label. Strict JSON rejects nonfinite measurements.
        if extra.get("lam") == float("inf"):
            extra["lam"] = "inf"
        rec = SolveRecord(self.campaign, kind, case, extra=extra)
        t0 = time.perf_counter()
        yield rec
        rec.seconds = time.perf_counter() - t0
        rec.peak_rss_mb = peak_rss_mb()
        self.records.append(rec)

    @staticmethod
    def fill(rec: SolveRecord, diagnostics: dict):
        """Copy the cost drivers a solver reports into a record."""
        rec.unknowns = int(diagnostics.get("unknowns", rec.unknowns))
        rec.lu_fill = int(diagnostics.get("lu_fill", rec.lu_fill))
        rec.gmres_iterations = int(diagnostics.get("gmres_iterations", rec.gmres_iterations))
        rec.phase_steps = int(diagnostics.get("phase_steps", rec.phase_steps))

    def as_dicts(self):
        return [asdict(r) for r in self.records]

    def total_seconds(self):
        return sum(r.seconds for r in self.records)
