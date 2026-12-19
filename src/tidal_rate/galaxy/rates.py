"""Integrate fixed-energy fluxes over ln(apocentre) in rates per year.

Kerr L² converts to galaxy units by r_g/r_h. The M–sigma relation is
from Schulze & Gebhardt (2011). Tail fractions use proxy weights.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq

from ..constants import C_SI, GM_SUN_SI, JULIAN_YEAR_SI, PARSEC_SI, SOLAR_STAR, Star
from ..transport.sink import slice_flux
from .dehnen import DehnenGalaxy

SIGMA_REF_SI = 1.0e5          # 100 km/s  } Schulze & Gebhardt (2011) M-sigma relation
MBH_REF = 7.58e6              # M_sun     }
MSIGMA_SLOPE = 4.32


@dataclass(frozen=True)
class GalaxyScales:
    mbh: float                # [M_sun]
    star: Star
    sigma: float              # [m/s]
    rh: float                 # [m]
    rg: float                 # [m]
    ln_lambda: float
    rate_unit: float          # sigma / r_h [1/yr]

    @property
    def rg_over_rh(self):
        return self.rg / self.rh

    @property
    def rh_pc(self):
        return self.rh / PARSEC_SI


def scales(mbh: float, star: Star = SOLAR_STAR) -> GalaxyScales:
    sigma = SIGMA_REF_SI * (mbh / MBH_REF) ** (1 / MSIGMA_SLOPE)
    gm = GM_SUN_SI * mbh
    rh = gm / sigma**2
    return GalaxyScales(mbh, star, sigma, rh, gm / C_SI**2, math.log(mbh / star.mass),
                        sigma / rh * JULIAN_YEAR_SI)


@dataclass
class Node:
    """Everything the energy integral needs at one apocentre."""
    ra: float
    energy: float
    jacobian: float           # |de / d ln r_a|
    coefficients: dict
    r0: float
    q: float
    prefactor: float          # K g h  [1/yr per unit e, per unit dF/dx]
    full_cone: float          # dGamma_full / de  [1/yr]

    @property
    def weight(self):
        """dGamma/du per unit dF/dx."""
        return self.jacobian * self.prefactor


def make_node(galaxy: DehnenGalaxy, sc: GalaxyScales, mean_llc2: float, ra: float) -> Node:
    e = float(galaxy.psi(ra))
    c = galaxy.coefficients(e)
    llc2 = sc.rg_over_rh * mean_llc2
    q = (64 * math.pi**2 / (3 * math.sqrt(2))) * sc.ln_lambda * (sc.star.mass / sc.mbh) * c["h"] / llc2
    K = sc.rate_unit * (128 * math.pi**4 / (3 * math.sqrt(2))) * sc.ln_lambda
    full = sc.rate_unit * 4 * math.pi**2 * (sc.mbh / sc.star.mass) * llc2 * c["g"]
    return Node(ra, e, galaxy.de_dlnra(ra), c, llc2 / c["lc2"], q, K * c["g"] * c["h"], full)


def isotropic_weight(node: Node) -> float:
    """dGamma/du for a spherical sink at R0 (Lambda-independent): the default truncation proxy."""
    return node.weight * 2 * float(slice_flux(node.r0, node.q * node.r0))


def band_weight(boundary, spec, outer: str = "lc", inner: str = "cap"):
    """Proxy dGamma/du for events between two nested regions (e.g. nonplunging), Lambda = 0.

    Near the Hills mass nonplunging events sit at more bound energies than the total,
    so the energy range must also follow this weight.
    """
    from ..transport.grid import Grid
    from ..transport.sink import solve

    def weight(node: Node) -> float:
        r = solve(Grid(boundary, node.r0, node.q, spec), 0.0)
        return node.weight * float(np.sum(r.k * (r.flux[outer] - r.flux[inner])))

    return weight


@dataclass
class EnergyGrid:
    nodes: list
    u: np.ndarray                         # ln r_a, ascending
    info: dict = field(default_factory=dict)


def apocentre_grid(galaxy: DehnenGalaxy, sc: GalaxyScales, mean_llc2: float, shape_max: float,
                   n_nodes: int = 49, rlc_max: float = 0.05, weight_cutoff: float = 1e-4,
                   proxies: dict | None = None, n_scan: int = 241) -> EnergyGrid:
    """Nodes uniform in ln r_a between the truncations (n_nodes = 4k + 1 for nesting).

    ``proxies`` maps names to node -> dGamma/du callables (default: the isotropic
    weight). The retained range is the union over proxies of where each exceeds
    ``weight_cutoff`` times its own peak, clipped at R_lc^max = rlc_max. The weight
    each proxy loses beyond the cuts is reported as a fraction of what is kept.
    """
    if (n_nodes - 1) % 4:
        raise ValueError("n_nodes must be 4k + 1 so that the half grid is also a Simpson grid")
    proxies = proxies or {"isotropic": isotropic_weight}
    llc2 = sc.rg_over_rh * mean_llc2

    def rlc_minus_cap(lr):
        _, lc2 = galaxy.circular(float(galaxy.psi(math.exp(lr))))
        return shape_max * llc2 / lc2 - rlc_max

    lo = math.log(1e-3)
    while rlc_minus_cap(lo) < 0:
        lo -= 2.0
    lr_cap = brentq(rlc_minus_cap, lo, math.log(1e3), xtol=1e-12)
    lr_out = math.log(1e4 * max(1.0, galaxy.a))
    lr_scan = np.linspace(lr_cap - 3.0, lr_out, n_scan)
    scan = [make_node(galaxy, sc, mean_llc2, math.exp(v)) for v in lr_scan]
    valid = np.array([n.r0 * shape_max < 0.5 for n in scan])   # proxies need R_lc < 1
    weights = {name: np.array([fn(n) if ok else 0.0 for n, ok in zip(scan, valid)])
               for name, fn in proxies.items()}
    cut = math.log(weight_cutoff)

    def bounds(w):
        with np.errstate(divide="ignore"):
            lw = np.log(w / w.max())
        above = np.flatnonzero(lw >= cut)
        k_lo, k_hi = above[0], above[-1]
        if k_hi == n_scan - 1:
            raise ValueError("a truncation proxy is still above the cutoff at the outer scan limit")

        def crossing(k0, k1):
            if not (np.isfinite(lw[k0]) and np.isfinite(lw[k1])):
                return lr_scan[k1 if np.isfinite(lw[k1]) else k0]
            t = (cut - lw[k0]) / (lw[k1] - lw[k0])
            return lr_scan[k0] + t * (lr_scan[k1] - lr_scan[k0])

        return (crossing(k_lo - 1, k_lo) if k_lo > 0 else lr_scan[0]), crossing(k_hi, k_hi + 1)

    per = {name: bounds(w) for name, w in weights.items()}
    lr_w_in = min(b[0] for b in per.values())
    lr_hi = max(b[1] for b in per.values())
    lr_lo = max(lr_w_in, lr_cap)
    u = np.linspace(lr_lo, lr_hi, n_nodes)
    nodes = [make_node(galaxy, sc, mean_llc2, math.exp(v)) for v in u]

    def part(w, mask):
        return float(simpson(w[mask], x=lr_scan[mask])) if mask.sum() > 1 else 0.0

    kept_mask = (lr_scan >= lr_lo) & (lr_scan <= lr_hi)
    truncated = {}
    for name, w in weights.items():
        kept = part(w, kept_mask)
        truncated[name] = {"outer": part(w, lr_scan >= lr_hi) / kept,
                           "inner": part(w, lr_scan <= lr_lo) / kept}
    info = {"ra_min": math.exp(lr_lo), "ra_max": math.exp(lr_hi),
            "inner_limited_by": "rlc_max" if lr_cap >= lr_w_in else "weight_cutoff",
            "ra_rlc_cap": math.exp(lr_cap),
            "proxy_bounds_ra": {k: (math.exp(a), math.exp(b)) for k, (a, b) in per.items()},
            "truncated_fraction": truncated,
            "scan_invalid_inner_points": int((~valid).sum()),
            "q_range": (min(n.q for n in nodes), max(n.q for n in nodes)),
            "r0_range": (min(n.r0 for n in nodes), max(n.r0 for n in nodes))}
    return EnergyGrid(nodes, u, info)


def integrate(u, values):
    """Simpson integral over u and the nested half-grid estimate (value, |full - half|)."""
    values = np.asarray(values, dtype=float)
    full = simpson(values, x=u, axis=0)
    half = simpson(values[::2], x=u[::2], axis=0)
    return full, np.abs(full - half)
