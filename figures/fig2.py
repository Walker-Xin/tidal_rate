"""Fig. 2. Kerr capture fluxes and the angular profile at q = 1."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, FixedLocator, LogFormatterMathtext

from _common import args, read_csv, read_json
import style
from style import WIDTH, COLORS

# (Lambda, colour, line style, line width, marker, label, line zorder, marker zorder);
# green (Lambda = 1) on top, purple (Lambda = 0) middle, orange (Lambda -> inf) bottom
STYLES = (("1", COLORS[0], "-", 1.3, "o", r"$\Lambda = 1$", 5, 8),
          ("0", COLORS[2], "-.", 1.15, "^", r"$\Lambda = 0$", 4, 7),
          ("inf", COLORS[1], "--", 1.2, "s", r"$\Lambda \to \infty$", 3, 6))
INSET_MARKERS = np.round(np.linspace(12, 243, 9)).astype(int)   # angular cells with profile markers
MARKERS = slice(1, -1, 2)     # every other interior point of the 50-point q grid, as in Fig. 3


def sweep(rates, model, scale):
    rows = sorted((r for r in rates if r["model"] == model and r["lambda"] == scale and r["delta_F"]),
                  key=lambda r: float(r["q"]))
    return tuple(np.array([float(r[k]) for r in rows]) for k in ("q", "ratio", "delta_F"))


def profile_inset(top, prof):
    ins = top.inset_axes([0.112, 0.515, 0.305, 0.405])
    ins.patch.set_facecolor("none")
    ins.axhline(1.0, color="0.68", ls=":", lw=0.55, zorder=1)
    for scale, color, ls, _, marker, _, z_line, z_mk in STYLES:
        rows = sorted((r for r in prof if r["lambda"] == scale), key=lambda r: float(r["x"]))
        x, sink, per = (np.array([float(r[k]) for r in rows]) for k in ("x", "sink", "periodic"))
        ins.plot(x, sink, color=color, ls=ls, lw=1.0, zorder=z_line)
        ins.plot(x[INSET_MARKERS], per[INSET_MARKERS], ls="none", marker=marker, ms=2.0, mfc="white",
                 mec=color, mew=0.52, zorder=z_mk)
    ins.set(xlim=(-1, 1), ylim=(0.14, 2.05))
    ins.set_xticks([-1, 0, 1])
    ins.set_xticklabels([r"$-1$", r"$0$", r"$1$"])
    ins.set_yticks([0.5, 1.0, 1.5])
    ins.minorticks_off()
    ins.tick_params(labelsize=6.0, length=1.6, width=0.45, pad=1.2, direction="in", color="0.45",
                    labelcolor="0.22", top=False, right=False)
    for side in ("top", "right"):
        ins.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ins.spines[side].set(linewidth=0.5, color="0.45")
    ins.set_xlabel(r"$x$", fontsize=6.4, labelpad=0.2)
    ins.set_ylabel("Norm. flux", fontsize=6.2, labelpad=1.2)
    ins.text(0.90, 0.80, r"$q=1$", transform=ins.transAxes, ha="right", va="top", fontsize=6.3, color="0.28")


def main():
    a = args(__doc__.splitlines()[0])
    d = a.results / "kerr_capture"
    prof = read_csv(d / "profiles.csv")
    rates = read_csv(d / "rates.csv")
    full_cone = read_json(d / "numbers.json")["full_cone_ratio"]["value"]

    style.apply()
    top_h, bot_h, gap, top_m, bot_m = 92.0, 52.0, 7.5, 4.0, 29.0    # points
    height = top_h + bot_h + gap + top_m + bot_m
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(WIDTH, height / 72.0),
                                      gridspec_kw={"height_ratios": (top_h, bot_h)})
    top.axhline(full_cone, color="0.75", ls=":", lw=0.72, zorder=1)
    top.axvline(1.0, color="0.78", ls=":", lw=0.65, zorder=1)
    bottom.axhline(0.0, color="0.75", ls=":", lw=0.72, zorder=1)
    bottom.axvline(1.0, color="0.78", ls=":", lw=0.65, zorder=1)
    for scale, color, ls, lw, marker, label, z_line, z_mk in STYLES:
        q, ratio, delta = sweep(rates, "sink", scale)
        top.plot(q, ratio, color=color, ls=ls, lw=lw, zorder=z_line)
        bottom.plot(q, 100.0 * delta, color=color, ls=ls, lw=lw, zorder=z_line)
        qp, ratio_p, delta_p = (v[MARKERS] for v in sweep(rates, "periodic", scale))
        points = dict(ls="none", marker=marker, ms=2.55, mfc="white", mec=color, mew=0.65, zorder=z_mk)
        top.plot(qp, ratio_p, **points)
        if scale != "1":                      # delta_F is zero by definition for Lambda = 1
            bottom.plot(qp, 100.0 * delta_p, **points)

    by_scale = {s[0]: s for s in STYLES}
    style.lambda_legend(top, [(by_scale[k][5], *by_scale[k][1:5]) for k in ("inf", "1", "0")],
                        loc="upper left", bbox_to_anchor=(0.61, 0.92))
    top.set(xscale="log", xlim=(1e-4, 1e4), ylim=(0.88, 3.95), ylabel=r"$F^-/F^+$")
    top.yaxis.set_major_locator(FixedLocator([1, 2, 3]))
    top.yaxis.set_minor_locator(AutoMinorLocator(2))
    style.ticks(top)
    top.tick_params(axis="x", labelbottom=False)
    top.text(0.972, 0.92, "(a)", transform=top.transAxes, ha="right", va="top", fontsize=8.2)
    profile_inset(top, prof)

    bottom.set(xlabel=r"$q$", ylabel=r"$\delta_F$ [%]", ylim=(-5.2, 5.2))
    bottom.xaxis.set_major_locator(FixedLocator(10.0 ** np.arange(-4, 5, 2)))
    bottom.xaxis.set_major_formatter(LogFormatterMathtext())
    bottom.yaxis.set_major_locator(FixedLocator([-4, 0, 4]))
    bottom.yaxis.set_minor_locator(AutoMinorLocator(2))
    style.ticks(bottom)
    bottom.text(0.972, 0.90, "(b)", transform=bottom.transAxes, ha="right", va="top", fontsize=8.2)
    fig.subplots_adjust(left=0.155, right=0.962, top=1.0 - top_m / height, bottom=bot_m / height,
                        hspace=2.0 * gap / (top_h + bot_h))
    for p in style.save(fig, "fig2", a.output):
        print(p)


if __name__ == "__main__":
    main()
