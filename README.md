# tidal_rate

Code and data for *Inclination Diffusion in Relativistic Loss Cones* (Wenkang Xin).

> **For Dissertation readers**: If you come from [arXiv:2606.18050](https://arxiv.org/abs/2606.18050), please go to tag [`dissertation-arxiv-v2`](https://github.com/Walker-Xin/tidal_rate/tree/dissertation-arxiv-v2).

## Reproduce

Python 3.13 and Make on macOS or Linux. Run from the repository root.

```sh
make venv               # PYTHON_BASE=<python3.13> if not on PATH
make test
make figures numbers    # from saved results
make all WORKERS=6      # full recalculation, several hours
```

| Figure | Campaign | Inputs | Results |
|---|---|---|---|
| [1](figures/fig1.py) | [Loss boundaries](campaigns/boundaries.py) | [Config](configs/boundaries.toml) | [Data](results/boundaries) |
| [2](figures/fig2.py) | [Kerr capture](campaigns/kerr_capture.py) | [Config](configs/kerr_capture.toml) | [Data](results/kerr_capture) |
| [3](figures/fig3.py) | [Dipole response](campaigns/dipole_response.py) | [Config](configs/dipole.toml) | [Data](results/dipole_response) |
| [4](figures/fig4.py) | [Nonplunging rates](campaigns/hills_galaxy.py) | [Config](configs/hills_galaxy.toml) | [Data](results/hills_galaxy) |

[Grid and error settings](configs/grid_rules.toml) · [Two-body derivation](derivations/derive_two_body_3d_block.wl)

## Structure

```text
src/tidal_rate/   solver package
  kerr/           tidal tensor, orbits, loss boundaries, Hills masses
  transport/      fixed-energy transport: sink, periodic removal, dipole response
  galaxy/         galaxy model and energy integral (rates per year)
campaigns/        one script per figure, plus validation and collect_numbers.py
configs/          campaign parameters; grid_rules.toml sets grids and error targets
results/          campaign outputs, each with meta.json (hashes, versions, timings)
  numbers.json    values quoted in the Letter, with error estimates
  validation/     convergence and error-estimate checks (report.md)
figures/          fig1-4.py read results/ only; output/ holds the PDFs and PNGs
inputs/           Kerr tidal tensor generated in Mathematica (hash-checked on load)
derivations/      Mathematica derivation of the two-body diffusion coefficients
tests/            pytest suite; fixtures/wolfram/ holds Wolfram reference values
```

## References

- [Kerr tidal tensor](inputs/Cloc_kerr.wl) from [tidal_zamo](https://github.com/Walker-Xin/tidal_zamo/blob/99c0a755e58840edfd974d0e8a98b591ec57cfe9/notebooks/tidal_tensor_kerr.nb) ([Xin & Mummery 2025](https://doi.org/10.1103/xdm3-48nb)), identical to the [dissertation copy](https://github.com/Walker-Xin/tidal_rate/blob/f23901f0f4e3edce1f656c1d5240dd6cbb3a8e49/loss_cone_boundaries/Cloc_kerr.wl)
  SHA-256 `84aaaa46089158a63bc4cb5b29342883c2bfd1700abb7ef1ebddd5374eeba4b6`
- [MMathPhys dissertation](https://arxiv.org/abs/2606.18050)
