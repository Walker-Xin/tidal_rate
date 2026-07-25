# Kerr TDE boundaries and two-body Fokker--Planck coefficients

This repository contains two compact Wolfram Language scripts supporting "A Semi-Analytical Loss Cone Theory for Tidal Disruption Event Rates Around Kerr Black Holes" (MMathPhys dissertation, University of Oxford, Trinity 2026).

The scripts provide:

1. Kerr tidal-disruption and direct-capture boundaries
   $L_{\rm tde}(x)$ and $L_{\rm cap}(x)$; and
2. the local two-body Fokker--Planck drift and diffusion coefficients
   in $(E,Y=L^2,x)$ and $(E,R,x)$, where
   $R=Y/L_c^2(E)$ and $x=L_z/L$.

## Requirements

- Wolfram Language / Mathematica 14.2 or later is recommended; the
  supplied scripts were checked with Mathematica 14.2.
- No third-party Wolfram packages are required.

Run commands below from the repository root. If `WolframKernel` is not
on `PATH`, replace it with the full path to the kernel executable.

## Kerr disruption and capture boundaries

`loss_cone_boundaries/tde_rates.wl` provides the numerical functions
used to calculate:

- the negative stretching eigenvalue of the local tidal tensor at the
  outer radial turning point;
- $L_{\rm tde}(x)$, defined by equality with the stellar self-gravity threshold;
- $L_{\rm cap}(x)$, defined by the innermost bound spherical orbit (IBSO) conditions.

The dissertation curves use:

- geodesic energy $\mathcal E=1$;
- $G=c=M_{\rm BH}=1$ in the Kerr calculation;
- $x=L_z/L$;
- a solar-mass, solar-radius star;
- $M_{\rm BH}=10^7M_\odot$;
- disruption calibration $\eta=1$;
- the tidal tensor evaluated at the equatorial plane at pericentre.

Generate the numerical tables and simple diagnostic plots with:

```bash
WolframKernel -script \
  loss_cone_boundaries/reproduce_boundary_curves.wl
```

Outputs are written to `loss_cone_boundaries/generated_output/`.
The JSON files in `loss_cone_boundaries/reference_output/` are the
archived outputs used in preparing the dissertation figures. The
reproduction driver generates equivalent data with the coordinate
named `x`; the archived files retain the original key `chi`.

For a fast one-point pipeline check:

```bash
TIDAL_RATE_QUICK=1 WolframKernel -script \
  loss_cone_boundaries/reproduce_boundary_curves.wl
```

Set `TIDAL_RATE_OUTPUT_DIR` to write the generated files somewhere
other than the default output directory.

Run a lightweight numerical check with:

```bash
WolframKernel -script loss_cone_boundaries/smoke_test.wl
```

## Symbolic two-body coefficient derivation

Run:

```bash
WolframKernel -noinit -noprompt \
  -run 'Get["symbolic/derive_two_body_3d_block.wl"]; Quit[]'
```

The script starts from local spherical velocity coordinates
$(v,\mu,\phi_v)$ and performs three related calculations:

1. a direct transformation to $(E,Y=L^2,x)$, exposing the exact block-diagonal diffusion tensor;
2. a secondary transformation to $(E,R,x)$, retaining the energy
   dependence of $L_c^2(E)$ internally and checking the result against
   a direct mechanical transformation;
3. a fixed-energy reduction to $(R,x;E)$, whose small-$R$ limit
   reproduces the coefficients used in the dissertation.

A successful run reports:

```text
D^(E x) = 0: True
D^(Y x) = 0: True
Exact (E,Y) + x block diagonal form: True
Secondary Y -> R Itô transformation: True
Direct mechanical drift check: True
Direct mechanical diffusion check: True
Agreement with appendix2.tex: True
ALL CHECKS PASSED: True
```

The printed coefficients are local. Using them in an orbit-averaged
Fokker--Planck equation requires the averaging and distribution
conventions of the host stellar-dynamical model.

## ZAMO tidal-tensor dependency

The generated tensor
`loss_cone_boundaries/Cloc_kerr.wl` is bundled so that the boundary
calculation is self-contained. It was produced using the symbolic ZAMO
tidal-tensor workflow developed in:

- [Walker-Xin/tidal_zamo](https://github.com/Walker-Xin/tidal_zamo)
- dependency snapshot:
  [`99c0a755e58840edfd974d0e8a98b591ec57cfe9`](https://github.com/Walker-Xin/tidal_zamo/tree/99c0a755e58840edfd974d0e8a98b591ec57cfe9)
- associated paper:
  [Xin & Mummery, arXiv:2511.21499](https://arxiv.org/abs/2511.21499)

Bundled tensor SHA-256:

```text
84aaaa46089158a63bc4cb5b29342883c2bfd1700abb7ef1ebddd5374eeba4b6
```

The ZAMO repository contains the derivation notebooks and the broader
geodesic/tidal-tensor implementation. This repository contains only the
specialized Kerr tensor consumed by the dissertation boundary
calculation.

## Related papers

- Wenkang Xin,
  [*A Semi-Analytical Loss Cone Theory for Tidal Disruption Event Rates
  Around Kerr Black Holes*](https://arxiv.org/abs/2606.18050),
  arXiv:2606.18050 (2026).
- Wenkang Xin and Andrew Mummery,
  [*Relativistic Tidal Tensor: General Solutions for Stationary
  Axisymmetric Spacetimes and the Hills Mass of Naked
  Singularities*](https://arxiv.org/abs/2511.21499),
  arXiv:2511.21499 (2025).

The code is released under GPL-3.0; see `LICENSE`.
