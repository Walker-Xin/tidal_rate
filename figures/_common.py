"""Shared argument handling for the figure scripts (read results/ only)."""
import argparse
import csv
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def args(description):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--results", type=Path, default=REPO / "results")
    ap.add_argument("--output", type=Path, default=REPO / "figures" / "output")
    return ap.parse_args()


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def read_json(path):
    return json.loads(Path(path).read_text())
