"""Fig. 3. Weak-dipole response and sink residuals relative to pericentre removal."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, FixedLocator, LogFormatterMathtext

from _common import args, read_csv
import style
from style import WIDTH, COLORS

R0 = 1e-6
Q_RANGE = (1e-4, 1e4)


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def main():
    a = args(__doc__.splitlines()[0])
    d = a.results / "dipole_response"
    analytic = sorted(read_csv(d / "analytic.csv"), key=lambda r: float(r["q"]))
    phase = sorted(read_csv(d / "periodic.csv"), key=lambda r: float(r["q"]))
    lam = lambda r: int(float(r["lambda"]))

    style.apply()
    top_h, bot_h, gap, top_m, bot_m = 64.0, 60.0, 7.5, 4.0, 29.0    # points
    height = top_h + bot_h + gap + top_m + bot_m
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(WIDTH, height / 72),
                                      gridspec_kw={"height_ratios": (top_h, bot_h)})
    reference = {"color": "0.70", "ls": ":", "lw": .72, "zorder": 1}
    slice_limit = 1 / np.log(1 / R0)
    two_body_limit = (1 + R0) / (2 * (1 - R0))
    for level in (slice_limit, two_body_limit, 1.):
        top.axhline(level, **reference)
    # green (Lambda = 1) drawn on top of purple (Lambda = 0)
    for scale, color, ls, marker, z_line, z_mk in ((0, COLORS[2], "-.", "^", 4, 7),
                                                   (1, COLORS[0], "-", "o", 5, 8)):
        model = [r for r in analytic if lam(r) == scale]
        samples = [r for r in phase if lam(r) == scale and r["display"] == "True"][1:-1:2]
        top.plot(col(model, "q"), col(model, "A_sink"), color=color, ls=ls, lw=1.35, zorder=z_line)
        top.plot(col(samples, "q"), col(samples, "A_phase"), ls="none", marker=marker, ms=2.6,
                 mfc="white", mec=color, mew=.68, zorder=z_mk)
    style.lambda_legend(top, [(r"$\Lambda = 1$", COLORS[0], "-", 1.35, "o"),
                              (r"$\Lambda = 0$", COLORS[2], "-.", 1.35, "^")],
                        loc="upper left", bbox_to_anchor=(0.10, 0.90))
    labels = {"transform": top.get_yaxis_transform(), "ha": "right", "va": "bottom", "fontsize": 7.2}
    top.text(.975, slice_limit + 0.025, r"$\simeq 0.07$", color=COLORS[2], **labels)
    top.text(.975, two_body_limit + 0.025, r"$\simeq 0.50$", color=COLORS[0], **labels)
    top.set(xscale="log", xlim=Q_RANGE, ylim=(-.05, 1.08), ylabel=r"$A_\Lambda$")
    top.yaxis.set_major_locator(FixedLocator([0.0, 0.5, 1.0]))
    top.yaxis.set_minor_locator(AutoMinorLocator(2))
    style.ticks(top)
    top.tick_params(axis="x", labelbottom=False)
    top.text(.028, .915, "(a)", transform=top.transAxes, ha="left", va="top", fontsize=8.2)

    bench = [r for r in phase if lam(r) == 1]
    q = col(bench, "q")
    bottom.axhline(0, color="0.75", ls=":", lw=.72)
    bottom.plot(q, 100 * col(bench, "delta_A"), color="0.35", ls="-", lw=1.25)
    bottom.plot(q, 100 * col(bench, "delta_0"), color="0.62", ls="--", lw=1.2)
    bottom.text(0.65, 5.2, r"$\Delta_A$", color="0.25", fontsize=7.4, ha="left", va="center")
    bottom.text(75.0, -5.2, r"$\Delta_0$", color="0.45", fontsize=7.4, ha="left", va="center")
    bottom.set(xlabel=r"$q$", ylabel=r"$\Delta$ [%]", ylim=(-8.5, 8.5))
    bottom.xaxis.set_major_locator(FixedLocator(10. ** np.arange(-4, 5, 2)))
    bottom.xaxis.set_major_formatter(LogFormatterMathtext())
    bottom.yaxis.set_major_locator(FixedLocator([-5, 0, 5]))
    bottom.yaxis.set_minor_locator(AutoMinorLocator(5))
    style.ticks(bottom)
    bottom.text(.028, .915, "(b)", transform=bottom.transAxes, ha="left", va="top", fontsize=8.2)
    fig.subplots_adjust(left=.155, right=.962, top=1 - top_m / height, bottom=bot_m / height,
                        hspace=2 * gap / (top_h + bot_h))
    for p in style.save(fig, "fig3", a.output):
        print(p)


if __name__ == "__main__":
    main()
