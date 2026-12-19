"""Fig. 4. Nonplunging rates and retrograde-to-prograde ratios."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, FixedLocator, LogFormatterMathtext, NullFormatter

from _common import args, read_csv, read_json
import style
from style import WIDTH, COLORS


def series(rows, spin, lam, model, key):
    sel = sorted((r for r in rows if float(r["spin"]) == spin and r["lambda"] == lam and r["model"] == model),
                 key=lambda r: float(r["mbh"]))
    return np.array([float(r["mbh"]) for r in sel]), np.array([float(r[key]) for r in sel])


def extend_cliff_to_floor(m, r, m_hills, y_floor=1.0e-9):
    """Display only: continue a reference curve whose last point lies above the panel floor down to
    y_floor with its local (M_Hills - M)^p slope from the last two points."""
    if r[-1] <= y_floor:
        return m, r
    dm1, dm2 = m_hills - m[-2], m_hills - m[-1]
    power = np.log(r[-1] / r[-2]) / np.log(dm2 / dm1)
    dm_end = dm2 * (y_floor / r[-1]) ** (1.0 / power)
    m_tail = np.linspace(m[-1], m_hills - dm_end, 12)[1:]
    return np.concatenate([m, m_tail]), np.concatenate([r, r[-1] * ((m_hills - m_tail) / dm2) ** power])


def main():
    a = args(__doc__.splitlines()[0])
    d = a.results / "hills_galaxy"
    rows = read_csv(d / "curves.csv")
    nums = read_json(d / "numbers.json")
    m_hills, m_polar = nums["M_hills_a099"], nums["M_polar_a099"]
    bnums = read_json(a.results / "boundaries" / "numbers.json")

    style.apply()
    top_h, bot_h, gap, top_m, bot_m = 76.0, 56.0, 7.5, 4.0, 29.0    # points
    height = top_h + bot_h + gap + top_m + bot_m
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(WIDTH, height / 72.0),
                                      gridspec_kw={"height_ratios": (top_h, bot_h)})
    c_l1, c_linf, c_l0 = COLORS[0], COLORS[1], COLORS[2]
    top.axvline(m_hills, color="0.75", ls=":", lw=0.75, zorder=1)
    bottom.axvline(m_hills, color="0.75", ls=":", lw=0.75, zorder=1)
    m00, r00 = series(rows, 0.0, "1", "sink", "Gamma_np")
    m75, r75 = series(rows, 0.75, "1", "sink", "Gamma_np")
    top.plot(*extend_cliff_to_floor(m00, r00, bnums["M_hills_a0"]["value"]), color="0.62", ls="-", lw=1.0, zorder=2)
    top.plot(*extend_cliff_to_floor(m75, r75, bnums["M_hills_a075"]["value"]), color="0.35", ls="-", lw=1.15, zorder=2)
    # green (Lambda = 1) on top, purple (Lambda = 0) middle, orange (Lambda -> inf) bottom
    styles = (("1", c_l1, "-", 1.35, 5, "o", 8), ("0", c_l0, "-.", 1.2, 4, "^", 7),
              ("inf", c_linf, "--", 1.25, 3, "s", 6))
    for key, color, ls, lw, z, marker, zm in styles:
        m, r = series(rows, 0.99, key, "sink", "Gamma_np")
        top.plot(m, r, color=color, ls=ls, lw=lw, zorder=z)
        mp, rp = series(rows, 0.99, key, "periodic", "Gamma_np")
        top.plot(mp, rp, ls="none", marker=marker, ms=2.55, mfc="white", mec=color, mew=0.62, zorder=zm)
    labels = {"1": r"$\Lambda = 1$", "0": r"$\Lambda = 0$", "inf": r"$\Lambda \to \infty$"}
    by_key = {s[0]: s for s in styles}
    style.lambda_legend(top, [(labels[k], *by_key[k][1:4], by_key[k][5]) for k in ("inf", "1", "0")],
                        loc="upper left", bbox_to_anchor=(0.03, 0.70))
    top.text(6.8e7, 4.5e-8, r"$a=0$", fontsize=7.0, color="0.45", ha="right", va="center")
    top.text(1.32e8, 2.8e-8, r"$a=0.75$", fontsize=7.0, color="0.25", ha="center", va="center")
    top.text(2.8e8, 1.8e-5, r"$a=0.99$", fontsize=7.2, color="0.18", ha="left", va="center")
    top.text(6.45e8, 1.6e-6, r"$M_{\mathrm{Hills}}$", fontsize=7.0, color="0.35", ha="left", va="center", rotation=90)
    top.set(xscale="log", yscale="log", xlim=(9.15e6, 1.0e9), ylim=(1.8e-9, 1.8e-4),
            ylabel=r"$\Gamma_{\mathrm{np}}\;[\mathrm{yr}^{-1}]$")
    top.yaxis.set_major_locator(FixedLocator([1e-8, 1e-7, 1e-6, 1e-5, 1e-4]))
    top.yaxis.set_major_formatter(LogFormatterMathtext())
    top.yaxis.set_minor_locator(FixedLocator([m * 10.0 ** e for e in range(-9, -3) for m in range(2, 10)]))
    top.yaxis.set_minor_formatter(NullFormatter())
    style.ticks(top)
    top.tick_params(axis="x", labelbottom=False)
    top.text(0.028, 0.09, "(a)", transform=top.transAxes, ha="left", va="bottom", fontsize=8.2)
    bottom.axhline(0.0, color="0.75", ls=":", lw=0.65, zorder=1)
    bottom.axvline(m_polar, color="0.78", ls=":", lw=0.65, zorder=1)
    for key, color, ls, lw, z, marker, zm in styles:
        m, h = series(rows, 0.99, key, "sink", "H_np")
        mh = np.concatenate([m[m < m_polar], [m_polar], m[m > m_polar]])
        hc = np.concatenate([h[m < m_polar], [0.0], h[m > m_polar]])
        bottom.plot(mh, hc, color=color, ls=ls, lw=lw, zorder=z)
        mp, hp = series(rows, 0.99, key, "periodic", "H_np")
        bottom.plot(mp[mp < m_polar], hp[mp < m_polar], ls="none", marker=marker, ms=2.55,
                    mfc="white", mec=color, mew=0.62, zorder=zm)
    bottom.text(1.48e8, 0.44, r"$\Gamma_{\mathrm{np}}^{-}=0$" + "\n" + r"$(x_{\mathrm{cross}}\geq 0)$",
                fontsize=7.0, color="0.35", ha="left", va="center")
    bottom.text(0.028, 0.105, "(b)", transform=bottom.transAxes, ha="left", va="bottom", fontsize=8.2)
    bottom.set(xscale="log", xlabel=r"$M_\bullet\;[M_\odot]$",
               ylabel=r"$\Gamma_{\mathrm{np}}^{-}/\Gamma_{\mathrm{np}}^{+}$", ylim=(-0.05, 0.90))
    bottom.xaxis.set_major_locator(FixedLocator([1e7, 1e8, 1e9]))
    bottom.xaxis.set_major_formatter(LogFormatterMathtext())
    bottom.xaxis.set_minor_locator(FixedLocator([m * 10.0 ** e for e in (7, 8) for m in range(2, 10)]))
    bottom.xaxis.set_minor_formatter(NullFormatter())
    bottom.yaxis.set_major_locator(FixedLocator([0.0, 0.4, 0.8]))
    bottom.yaxis.set_minor_locator(AutoMinorLocator(2))
    style.ticks(bottom)
    fig.subplots_adjust(left=0.175, right=0.962, top=1.0 - top_m / height, bottom=bot_m / height,
                        hspace=2.0 * gap / (top_h + bot_h))
    for p in style.save(fig, "fig4", a.output):
        print(p)


if __name__ == "__main__":
    main()
