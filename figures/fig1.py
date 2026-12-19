"""Fig. 1. Kerr capture and disruption boundaries."""
import numpy as np
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
from matplotlib.transforms import offset_copy

from _common import args, read_csv, read_json
import style
from style import MAGENTA as DISRUPTION, WIDTH
import matplotlib.pyplot as plt

CAPTURE = "0.35"
XLABEL = r"$x=L_z/L$"
YLABEL = r"$L/(GM_\bullet c^{-1})$"


def mass_label(m):
    e = int(np.floor(np.log10(m)))
    mant = m / 10.0**e
    return rf"$10^{{{e}}}M_\odot$" if np.isclose(mant, 1.0) else rf"${mant:g}\times10^{{{e}}}M_\odot$"


def diffusion_marker(ax):
    """Direction arrows only; their lengths do not encode diffusion rates."""
    arrow = dict(arrowstyle="<->", mutation_scale=5.0, lw=0.65, color="0.25", fill=False,
                 shrinkA=0, shrinkB=0, capstyle="round", joinstyle="round", zorder=5)
    fig = ax.get_figure()
    half = 5.75 * fig.dpi / 72
    label_tf = offset_copy(ax.transAxes, fig=fig, x=4, units="points")
    for center, direction, label in (((0.205, 0.892), (1, 0), "inclination diffusion"),
                                     ((0.650, 0.892), (0, 1), "magnitude diffusion")):
        c_px = ax.transAxes.transform(center)
        o_px = half * np.asarray(direction)
        start, end = ax.transAxes.inverted().transform([c_px - o_px, c_px + o_px])
        ax.add_patch(FancyArrowPatch(start, end, transform=ax.transAxes, **arrow))
        lx = end[0] if direction[0] else center[0]
        ax.text(lx, center[1], label, transform=label_tf, va="center", fontsize=7.0, color="0.25")


def main():
    a = args(__doc__.splitlines()[0])
    rows = read_csv(a.results / "boundaries" / "figure1_curves.csv")
    col = lambda k: np.array([float(r[k]) if r[k] else np.nan for r in rows])
    x, cap, tde7, tde8 = col("x"), col("L_cap"), col("L_tde_M1e7"), col("L_tde_M8e7")
    numbers = read_json(a.results / "boundaries" / "numbers.json")
    x_cross = numbers["x_cross_M8e7"]["value"]
    l_cross = float(np.interp(x_cross, x, cap))

    style.apply()
    fig, ax = plt.subplots(figsize=(WIDTH, 0.58 * WIDTH))
    fig.subplots_adjust(left=0.145, right=0.962, bottom=0.195, top=0.975)
    ax.fill_between(x, 0, cap, color=CAPTURE, alpha=0.085, linewidth=0, zorder=0)
    ax.fill_between(x, cap, tde7, color=DISRUPTION, alpha=0.075, linewidth=0, zorder=0)
    ax.plot(x, cap, color=CAPTURE, lw=1.3, zorder=3)
    ax.plot(x, tde7, color=DISRUPTION, lw=1.25, ls="--", zorder=3)
    ax.set(xlim=(-1, 1), ylim=(0, 7.55), xlabel=XLABEL)
    ax.xaxis.set_major_locator(MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_major_locator(MultipleLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(4))
    ax.tick_params(which="major", length=3, width=0.5, pad=2.0)
    ax.tick_params(which="minor", length=1.5, width=0.5)
    ax.text(-0.05, 4.92, "Tidal disruption", ha="center", va="center", fontsize=8.1, color="0.20")
    ax.text(-0.40, 2.0, "Capture", ha="center", va="center", fontsize=8.1, color="0.20")
    ax.text(-0.96, 0.30, r"$\leftarrow$ retrograde", ha="left", va="bottom", fontsize=6.6, color="0.42")
    ax.text(0.96, 0.30, r"prograde $\rightarrow$", ha="right", va="bottom", fontsize=6.6, color="0.42")
    ax.text(-0.89, 6.05, r"$L_{\rm tde}$", color=DISRUPTION, fontsize=8.1, ha="left", va="bottom")
    ax.text(-0.89, 4.82, r"$L_{\rm cap}$", color=CAPTURE, fontsize=8.1, ha="left", va="bottom")
    diffusion_marker(ax)
    # dotted disruption boundary of the heavier black hole, from x_cross
    keep = x >= x_cross
    xd = np.concatenate([[x_cross], x[keep]])
    ld = np.concatenate([[l_cross], tde8[keep]])
    ax.plot(xd, ld, color=DISRUPTION, lw=1.15, ls=(0, (1.1, 1.3)), zorder=3)
    ax.plot([x_cross], [l_cross], marker="o", ms=3.4, mfc="white", mec="0.15", mew=0.7, zorder=6)
    ax.text(x_cross, l_cross + 0.17, r"$x_{\rm cross}$", ha="center", va="bottom", fontsize=7.0, color="0.15")
    ax.text(0.97, 5.62, mass_label(1e7), ha="right", va="bottom", fontsize=6.8, color=DISRUPTION)
    ax.text(0.97, 3.48, mass_label(8e7), ha="right", va="bottom", fontsize=6.8, color=DISRUPTION)
    ax.set_ylabel(YLABEL, labelpad=3)
    for p in style.save(fig, "fig1", a.output):
        print(p)


if __name__ == "__main__":
    main()
