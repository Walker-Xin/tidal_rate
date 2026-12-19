"""Campaign plumbing: output directory, extra options, records and metadata."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from tidal_rate import provenance, runner

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "campaigns" / "boundaries.py"


def test_default_output(tmp_path, monkeypatch):
    monkeypatch.setattr(runner, "RESULTS", tmp_path / "results")
    c = runner.Campaign("boundaries", SCRIPT, [])
    assert c.output == tmp_path / "results" / "boundaries" and c.output.is_dir()


def test_extra_options(tmp_path):
    c = runner.Campaign("boundaries", SCRIPT, ["--output", str(tmp_path), "--workers", "3"],
                        options={"--workers": {"type": int, "default": 1}})
    assert c.args.workers == 3


def test_meta_records_hashes_and_solves(tmp_path):
    c = runner.Campaign("boundaries", SCRIPT, ["--output", str(tmp_path)])
    with c.recorder.solve("x", "y"):
        pass
    path = c.write_json("meta.json", c.meta(records=c.recorder.as_dicts()))
    data = json.loads(path.read_text())
    assert data["records"][0]["kind"] == "x"
    assert data["code_hash"] == provenance.code_hash(SCRIPT)
    assert data["config_hash"] == provenance.config_hash(REPO / "configs" / "boundaries.toml")


def test_csv_cells_are_plain_numbers(tmp_path):
    c = runner.Campaign("boundaries", SCRIPT, ["--output", str(tmp_path)])
    assert runner._cell(np.float64(0.1)) == "0.1" and runner._cell(np.float32(0.5)) == "0.5"
    assert runner._cell(np.int64(3)) == 3 and runner._cell(float("inf")) == "inf"
    c.write_csv("t.csv", [{"a": np.float64(0.25), "b": np.int64(2)}])
    row = next(csv.DictReader(open(c.output / "t.csv")))
    assert float(row["a"]) == 0.25 and int(row["b"]) == 2


def test_no_output_after_config_change(tmp_path, monkeypatch):
    c = runner.Campaign("boundaries", SCRIPT, ["--output", str(tmp_path)])
    monkeypatch.setattr(provenance, "config_hash", lambda path: "changed")
    for write in (lambda: c.write_csv("t.csv", [{"a": 1}]), lambda: c.write_json("t.json", {})):
        with pytest.raises(RuntimeError, match="changed during the run"):
            write()
    assert not any(tmp_path.iterdir())
