"""Campaign hashes and source state at launch. Generated outputs are excluded."""
from __future__ import annotations

import hashlib
import platform
import subprocess
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PACKAGE = REPO / "src" / "tidal_rate"
GRID_RULES = REPO / "configs" / "grid_rules.toml"
INPUTS = (REPO / "inputs" / "Cloc_kerr.wl",)


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def tree_hash(paths) -> str:
    h = hashlib.sha256()
    for p in sorted(Path(p) for p in paths):
        h.update(str(p.relative_to(REPO)).encode())
        h.update(sha256(p).encode())
    return h.hexdigest()


def code_hash(script: Path) -> str:
    script = Path(script).resolve()
    files = list(PACKAGE.rglob("*.py")) + [script, GRID_RULES, *INPUTS]
    if script.name == "validation.py":
        files.extend(script.with_name(name) for name in
                     ("sink_convergence.py", "grid_rules_check.py", "periodic_convergence.py"))
    return tree_hash(files)


def config_hash(config: Path) -> str:
    return sha256(config)


def git_state() -> dict:
    """Record source changes independently of generated campaign and figure outputs."""
    def run(*args):
        return subprocess.run(["git", *args], cwd=REPO, capture_output=True,
                              check=True, text=True).stdout.strip()

    try:
        if Path(run("rev-parse", "--show-toplevel")).resolve() != REPO:
            raise ValueError("not a checkout of this repository")
        changes = run("status", "--porcelain", "--no-renames", "--", ".",
                      ":(exclude)results", ":(exclude)figures/output")
        return {"commit": run("rev-parse", "HEAD"), "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
                "dirty": bool(changes)}
    except (FileNotFoundError, subprocess.CalledProcessError, ValueError):
        # A source archive has no trustworthy Git state.
        return {"commit": None, "branch": None, "dirty": None}


def versions() -> dict:
    import matplotlib
    import numpy
    import scipy
    return {"python": platform.python_version(), "numpy": numpy.__version__,
            "scipy": scipy.__version__, "matplotlib": matplotlib.__version__,
            "machine": platform.machine(), "system": platform.system()}


def meta(name: str, script: Path, config: Path, extra: dict | None = None) -> dict:
    return {"campaign": name,
            "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "code_hash": code_hash(script), "config_hash": config_hash(config),
            "config": str(Path(config).relative_to(REPO)),
            "inputs": {str(p.relative_to(REPO)): sha256(p) for p in INPUTS},
            "grid_rules_sha256": sha256(GRID_RULES),
            "git": git_state(), "versions": versions(), **(extra or {})}
