"""Figures for the 2014 comparison. Run after compare.py."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compare import PEAKS, TOLERANCE, TEST, BLEND, FAINT, predictions
from photometry import contrasts

HERE = Path(__file__).resolve().parent
BLUE, GREEN, RUST, GRAY = "#1557a0", "#007562", "#a23f14", "#53606d"
plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                     "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
                     "font.size": 10, "xtick.labelsize": 9, "pdf.fonttype": 42,
                     "axes.linewidth": .65, "xtick.major.width": .65})


def panel(labels, limits, xlabel):
    fig, axis = plt.subplots(figsize=(6.1, 2.26))
    fig.subplots_adjust(left=.174, right=.985, bottom=.23, top=.97)
    axis.spines[["top", "left", "right"]].set_visible(False)
    axis.set(yticks=np.arange(len(labels)), yticklabels=labels, xlim=limits, xlabel=xlabel,
             ylim=(-.55, len(labels)-.24))
    axis.tick_params(axis="y", length=0, pad=6)
    for y in range(len(labels)):
        axis.axhline(y, c="#e1e4e6", lw=.65, zorder=-1)
    axis.axvline(0, c="#919ba4", lw=.7, ls="--", zorder=-1)
    return fig, axis


def offsets():
    x = predictions()
    fig, a = panel(["Faint", "Blends", "Primary test", "Controls", "Keck peaks"],
                   (-16, 33), "Signed distance from nucleus (arcsec)")
    a.set_xticks(np.arange(-15, 31, 5))
    for p in PEAKS:
        a.axvspan(p - TOLERANCE, p + TOLERANCE, color="#e1eaf2", lw=0, zorder=-2)
        a.scatter(p, 4, s=22, marker="v", color="black")
        a.text(p, 4.18, f"{p:.1f}", ha="center", fontsize=9)
    for y, names, color in [(3, ("B", "C", "A"), GREEN), (2, TEST, BLUE),
                            (1, BLEND, GRAY), (0, FAINT, GRAY)]:
        for name in names:
            c = RUST if name == "n7" else color
            a.scatter(x[name], y, color=c, s=19 if y or name == "n7" else 10,
                      marker="D" if y == 2 else "o", lw=0)
            if name == "C" or (y == 0 and name != "n7"):
                continue
            label = {"B": "B/C", "F3": "F3 (J)"}.get(name, name)
            a.text(x[name], y + .19, label, ha="center", color=c, fontsize=9)
    fig.savefig(HERE / "offsets.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def brightness():
    ratios = contrasts(pd.read_csv(HERE / "photometry.csv")).loc[
        lambda q: q.index.get_level_values("radius") == .12, "difference"]
    labels = ["n7", "F5", "F3", "F2", "A"]
    fig, a = panel(["n7", "F5", "F3 (J)", "F2", "A"], (-.3, 2.13),
                   "Hubble aperture contrast relative to the nucleus (percent)")
    a.set_xticks(np.arange(0, 2.1, .5))
    a.axvline(1., c=RUST, lw=.9, ls=":")
    for y, label in enumerate(labels):
        values = ratios.xs(label, level="track").dropna()
        visits = values.groupby("visit").median()
        a.scatter(visits, y + np.linspace(-.20, .20, len(visits)), s=15, color="#778593", lw=0)
        a.scatter(values.median(), y, s=36, marker="D", color=BLUE, edgecolors="white", lw=.5)
    fig.savefig(HERE / "brightness.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    offsets()
    brightness()
