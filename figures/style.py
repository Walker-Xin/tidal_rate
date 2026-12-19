"""Shared single-column style. Keep plotting independent of solver hashes."""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "tidal_rate_mpl"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import scienceplots  # noqa: E402,F401  (registers the styles)

WIDTH = 246 / 72.27                       # PRL single column [in]
COLORS = plt.get_cmap("Dark2").colors
GREEN, ORANGE, PURPLE, MAGENTA = COLORS[0], COLORS[1], COLORS[2], COLORS[3]

RC = {
    "font.size": 8.2, "axes.labelsize": 8.2, "axes.titlesize": 8.2,
    "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 6.8,
    "axes.formatter.use_mathtext": True, "figure.dpi": 180, "savefig.dpi": 360,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.bbox": "standard", "savefig.facecolor": "white",
}

STEMS = {"fig1": "figure_loss_boundaries", "fig2": "figure_kerr_capture_sink_pericentre",
         "fig3": "figure_dipole_sink_benchmark", "fig4": "figure_hills_galaxy_rates"}


def apply() -> None:
    plt.style.use(["science", "high-vis", "no-latex"])
    plt.rcParams.update(RC)


def ticks(ax) -> None:
    """Major/minor tick lengths shared by all panels."""
    ax.tick_params(which="major", length=3.0, width=0.55, pad=2.0)
    ax.tick_params(which="minor", length=1.5, width=0.5)


def lambda_legend(ax, entries, **kwargs):
    """Legend of Lambda styles, each handle the sink line with the periodic marker on it.

    ``entries`` is a sequence of (label, colour, line style, line width, marker), top to bottom.
    """
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=c, ls=ls, lw=lw, marker=m, ms=2.9, mfc="white", mec=c, mew=0.68)
               for _, c, ls, lw, m in entries]
    opts = dict(frameon=False, fontsize=7.0, numpoints=1, handlelength=2.1, handletextpad=0.45,
                labelspacing=0.26, borderaxespad=0.0, borderpad=0.2)
    opts.update(kwargs)
    return ax.legend(handles, [e[0] for e in entries], **opts)


def save(fig, fig_id: str, output: Path) -> list[Path]:
    paths = []
    for ext in ("pdf", "png"):
        d = Path(output) / ext
        d.mkdir(parents=True, exist_ok=True)
        path = d / f"{STEMS[fig_id]}.{ext}"
        # no creation date in the PDF, so unchanged figures stay byte-identical
        fig.savefig(path, facecolor="white", metadata={"CreationDate": None} if ext == "pdf" else None)
        paths.append(path)
    plt.close(fig)
    return paths
