"""Redraw Figs. 1–4 and copy the PDFs and PNGs to an existing directory."""
from __future__ import annotations

import argparse
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "output"
STEMS = ("figure_loss_boundaries", "figure_kerr_capture_sink_pericentre",
         "figure_dipole_sink_benchmark", "figure_hills_galaxy_rates")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render() -> None:
    for n in range(1, 5):
        subprocess.run([sys.executable, "-W", "ignore", f"fig{n}.py"], cwd=HERE, check=True,
                       stdout=subprocess.DEVNULL)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("dest", type=Path, help="manuscript figure directory")
    ap.add_argument("--no-render", action="store_true", help="copy figures/output without redrawing")
    ap.add_argument("--dry-run", action="store_true", help="report changes without copying")
    a = ap.parse_args(argv)
    if not a.dest.is_dir():
        ap.error(f"{a.dest} is not a directory")
    if not a.no_render:
        render()
    changed = 0
    for stem in STEMS:
        for ext in ("pdf", "png"):
            src, dst = OUTPUT / ext / f"{stem}.{ext}", a.dest / f"{stem}.{ext}"
            if not src.exists():
                ap.error(f"missing {src.relative_to(HERE.parent)}; run without --no-render")
            state = "new" if not dst.exists() else ("unchanged" if sha256(dst) == sha256(src) else "updated")
            if state != "unchanged":
                changed += 1
                if not a.dry_run:
                    shutil.copy2(src, dst)
            print(f"{state:9s} {dst.name}  sha256 {sha256(src)[:12]}")
    verb = "would change" if a.dry_run else "changed"
    print(f"{changed} file(s) {verb} in {a.dest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
