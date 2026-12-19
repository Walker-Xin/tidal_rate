"""Isotropic Dehnen model with a central black hole. G = M_bh = r_h = sigma = 1.

Binding energy e = -E/sigma^2. The Eddington DF g(e) and diffusion integral
h(e) follow the conventions of Cohn & Kulsrud (1978) and Merritt (2013, §6.1).
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq


@lru_cache(maxsize=16)
def _gauss01(n: int):
    x, w = leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


class DehnenGalaxy:
    def __init__(self, gamma: float = 1.0, mu_gal: float = 500.0, n_table: int = 9600, nq: int = 96):
        if not 0.5 <= gamma < 2.0:
            raise ValueError("this implementation supports 0.5 <= gamma < 2")
        if mu_gal <= 2.0:
            raise ValueError("need M_gal > 2 M_bh")
        self.gamma, self.mu_gal, self.nq = float(gamma), float(mu_gal), int(nq)
        self.a = (mu_gal / 2.0) ** (1.0 / (3.0 - gamma)) - 1.0
        self.name = f"dehnen_g{gamma:g}"
        self._r_breaks = (0.1, 1.0, self.a)
        # r(psi) table for Newton starting points
        r_tab = np.geomspace(1e-9, 1e10, 4001)
        self._lnr_of_lnpsi = PchipInterpolator(np.log(self.psi(r_tab))[::-1], np.log(r_tab)[::-1])
        # Eddington table
        self.e_table = np.geomspace(1e-7, 1e7, n_table)
        self.g_table = np.array([self.g_direct(e) for e in self.e_table])
        if not np.all(np.isfinite(self.g_table) & (self.g_table > 0)):
            raise ValueError("Eddington inversion produced a non-positive DF")
        self._ln_g = CubicSpline(np.log(self.e_table), np.log(self.g_table))
        # I0(e) = int_0^e g de' = int g e d(ln e): exact antiderivative of a spline of g e
        # in ln e, plus the e^(5/2) tail below the table
        ge = CubicSpline(np.log(self.e_table), self.g_table * self.e_table).antiderivative()
        i0 = ge(np.log(self.e_table)) - ge(np.log(self.e_table[0])) + self.g_table[0] * self.e_table[0] / 3.5
        self._ln_i0 = CubicSpline(np.log(self.e_table), np.log(i0))

    # ------------------------------------------------------------- profile
    def density(self, r):
        r = np.asarray(r, dtype=float)
        a, g = self.a, self.gamma
        return (3 - g) * self.mu_gal / (4 * math.pi * a**3) * (r / a) ** (-g) * (1 + r / a) ** (g - 4)

    def mass_stars(self, r):
        r = np.asarray(r, dtype=float)
        return self.mu_gal * (r / (r + self.a)) ** (3 - self.gamma)

    def psi(self, r):
        r = np.asarray(r, dtype=float)
        a, g = self.a, self.gamma
        # 1 - (r/(r+a))^(2-g) written without cancellation at r >> a
        stars = (self.mu_gal / (a * (2 - g))) * (-np.expm1(-(2 - g) * np.log1p(a / r)))
        return 1.0 / r + stars

    def dpsi_dr(self, r):
        r = np.asarray(r, dtype=float)
        return -(1.0 + self.mass_stars(r)) / r**2

    def d2psi_dr2(self, r):
        r = np.asarray(r, dtype=float)
        return 2 * (1.0 + self.mass_stars(r)) / r**3 - 4 * math.pi * self.density(r)

    def radius(self, psi):
        """r(psi) by Newton in ln r from a table guess (vectorised)."""
        psi = np.asarray(psi, dtype=float)
        lr = self._lnr_of_lnpsi(np.log(psi))
        for _ in range(8):
            r = np.exp(lr)
            step = (self.psi(r) - psi) / (r * self.dpsi_dr(r))
            lr = lr - step
            if np.max(np.abs(step)) < 1e-15:
                break
        return np.exp(lr)

    def _d2rho_dpsi2(self, r):
        r = np.asarray(r, dtype=float)
        a, g = self.a, self.gamma
        rho = self.density(r)
        u1 = -g / r - (4 - g) / (r + a)              # d ln rho / dr
        u2 = g / r**2 + (4 - g) / (r + a) ** 2       # -d u1 / dr
        drho, d2rho = rho * u1, rho * (u1 * u1 + u2)
        dp, d2p = self.dpsi_dr(r), self.d2psi_dr2(r)
        return (d2rho * dp - drho * d2p) / dp**3

    # ----------------------------------------------------------------- DF
    def g_direct(self, e: float) -> float:
        """Eddington integral at one energy (no interpolation)."""
        u, w = _gauss01(self.nq)
        cuts = [0.0]
        for rb in sorted(self._r_breaks, reverse=True):     # increasing psi
            pb = float(self.psi(rb))
            if 1e-14 * e < pb < (1 - 1e-12) * e:
                cuts.append(math.asin(math.sqrt(pb / e)))
        cuts.append(math.pi / 2)
        total = 0.0
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            th = lo + (hi - lo) * u
            r = self.radius(e * np.sin(th) ** 2)
            total += (hi - lo) * float(np.sum(w * self._d2rho_dpsi2(r) * np.sin(th)))
        return 2 * math.sqrt(e) * total / (math.sqrt(8) * math.pi**2)

    def g(self, e):
        e = np.asarray(e, dtype=float)
        out = np.empty(e.shape)
        lo, hi = self.e_table[0], self.e_table[-1]
        mid = (e >= lo) & (e <= hi)
        out[mid] = np.exp(self._ln_g(np.log(e[mid])))
        out[e < lo] = self.g_table[0] * (e[e < lo] / lo) ** 2.5
        out[e > hi] = self.g_table[-1] * (e[e > hi] / hi) ** (self.gamma - 1.5)
        return out if out.ndim else float(out)

    def i0(self, e: float) -> float:
        lo, hi = self.e_table[0], self.e_table[-1]
        if e < lo:
            return float(self.g(e) * e / 3.5)
        if e <= hi:
            return float(np.exp(self._ln_i0(math.log(e))))
        p = self.gamma - 0.5
        base = float(np.exp(self._ln_i0(math.log(hi))))
        return base + self.g_table[-1] * hi / p * ((e / hi) ** p - 1)

    def density_from_df(self, r):
        """rho(r) = 4 pi sqrt(2) int_0^psi g(e) sqrt(psi - e) de: checks the inversion."""
        u, w = _gauss01(max(self.nq, 128))
        out = []
        for rr in np.atleast_1d(r):
            p = float(self.psi(rr))
            cuts = [0.0]
            for rb in sorted(self._r_breaks + (0.01,), reverse=True):
                pb = float(self.psi(rb))
                if 1e-14 * p < pb < (1 - 1e-12) * p:
                    cuts.append(math.asin(math.sqrt(pb / p)))
            cuts.append(math.pi / 2)
            acc = 0.0
            for lo, hi in zip(cuts[:-1], cuts[1:]):       # e = p sin^2(th)
                th = lo + (hi - lo) * u
                acc += (hi - lo) * float(np.sum(w * self.g(p * np.sin(th) ** 2) * np.sin(th) * np.cos(th) ** 2))
            out.append(8 * math.pi * math.sqrt(2) * p**1.5 * acc)
        return np.array(out)

    # -------------------------------------------------------------- orbits
    def apocentre(self, e: float) -> float:
        return float(self.radius(e))

    def de_dlnra(self, ra: float) -> float:
        """|de / d ln r_a| = r_a |psi'(r_a)|."""
        return float(-ra * self.dpsi_dr(ra))

    def circular(self, e: float) -> tuple[float, float]:
        """(r_c, L_c^2) of the circular orbit with binding energy e."""
        ra = self.apocentre(e)
        f = lambda lr: float(self.psi(math.exp(lr)) + 0.5 * math.exp(lr) * self.dpsi_dr(math.exp(lr))) - e
        lo = math.log(ra) - 4
        while f(lo) <= 0:
            lo -= 4
        rc = math.exp(brentq(f, lo, math.log(ra), xtol=1e-15, rtol=1e-15))
        return rc, float(-rc**3 * self.dpsi_dr(rc))

    def _radial_nodes(self, ra: float):
        u, w = _gauss01(self.nq)
        cuts = [0.0] + [math.asin(math.sqrt(rb / ra)) for rb in sorted(self._r_breaks)
                        if 1e-12 * ra < rb < (1 - 1e-12) * ra] + [math.pi / 2]
        r, wr = [], []
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            th = lo + (hi - lo) * u
            r.append(ra * np.sin(th) ** 2)
            wr.append((hi - lo) * w * 2 * ra * np.sin(th) * np.cos(th))     # dr weights
        return np.concatenate(r), np.concatenate(wr)

    def coefficients(self, e: float) -> dict:
        """g, h (and parts), r_a, r_c, L_c^2 and the radial period P at binding energy e."""
        ra = self.apocentre(e)
        rc, lc2 = self.circular(e)
        r, wr = self._radial_nodes(ra)
        delta = self.psi(r) - e
        if np.any(delta <= 0):
            raise ValueError(f"psi - e <= 0 inside the orbit at e = {e}")
        period = float(math.sqrt(2) * np.sum(wr / np.sqrt(delta)))
        weight = r * r * wr / np.sqrt(delta)
        h0 = float(np.sum(weight)) * self.i0(e)
        e_breaks = sorted(float(self.psi(rb)) for rb in self._r_breaks)
        u, w = _gauss01(self.nq)
        ihalf, ithree = np.empty(len(r)), np.empty(len(r))
        for k, (pr, dk) in enumerate(zip(e + delta, delta)):
            cuts = [0.0] + sorted(math.sqrt((pr - eb) / dk) for eb in e_breaks
                                  if e + 1e-12 * dk < eb < pr - 1e-12 * dk) + [1.0]
            s = np.concatenate([lo + (hi - lo) * u for lo, hi in zip(cuts[:-1], cuts[1:])])
            ws = np.concatenate([(hi - lo) * w for lo, hi in zip(cuts[:-1], cuts[1:])])
            gp = self.g(pr - dk * s * s)
            ihalf[k] = dk * np.sum(2 * s**2 * gp * ws)
            ithree[k] = dk * np.sum(2 * s**4 * gp * ws)
        h_half, h_three = float(np.sum(weight * ihalf)), float(np.sum(weight * ithree))
        return {"energy": float(e), "ra": ra, "rc": rc, "lc2": lc2, "period": period,
                "g": float(self.g(e)), "h": 2 * h0 + 3 * h_half - h_three,
                "h0": h0, "h_half": h_half, "h_three_half": h_three}
