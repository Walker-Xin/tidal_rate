"""Collect campaign values, errors and source hashes in results/numbers.json."""
import csv
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CAMPAIGNS = ("boundaries", "kerr_capture", "dipole_response", "hills_galaxy")


def match_error(entry):
    with open(REPO / "results" / "hills_galaxy" / "curves.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    pick = lambda spin, lam: {float(r["mbh"]): r for r in rows
                              if float(r["spin"]) == spin and r["lambda"] == lam and r["model"] == "sink"}
    a99, a75 = pick(0.99, "inf"), pick(0.75, "1")
    best = max(entry["masses"], key=lambda m: abs(float(a99[m]["Gamma_np"]) / float(a75[m]["Gamma_np"]) - 1))
    ratio = float(a99[best]["Gamma_np"]) / float(a75[best]["Gamma_np"])
    err = ratio * (float(a99[best]["Gamma_np_rel_err"]) + float(a75[best]["Gamma_np_rel_err"]))
    return err, best


def main():
    out = {}
    for name in CAMPAIGNS:
        path = REPO / "results" / name / "numbers.json"
        if not path.exists():
            raise SystemExit(f"missing {path.relative_to(REPO)}; run the campaign first")
        meta = json.loads((path.parent / "meta.json").read_text())
        for key, entry in json.loads(path.read_text()).items():
            entry = dict(entry) if isinstance(entry, dict) else {"value": entry}
            out[f"{name}.{key}"] = {**entry, "source": str(path.relative_to(REPO)),
                                    "code_hash": meta.get("code_hash"), "config_hash": meta.get("config_hash")}
    for key in ("M_hills_a099", "M_polar_a099"):
        e = out[f"hills_galaxy.{key}"]
        if "error" not in e:
            b = out[f"boundaries.{key}"]
            e.update(error=b["error"], error_basis=f"as boundaries.{key}")
    e = out.get("hills_galaxy.match_a099_Linf_vs_a075_L1")
    if e is not None and "error" not in e:
        err, mass = match_error(e)
        e.update(error=err, at_mass=mass, error_basis="sum of the two rates' relative errors at the peak mass")
    (REPO / "results" / "numbers.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    missing = [k for k, v in out.items() if "error" not in v]
    print(f"results/numbers.json: {len(out)} numbers" + (f"; without error: {missing}" if missing else ""))


if __name__ == "__main__":
    main()
