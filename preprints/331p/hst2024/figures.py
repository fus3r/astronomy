"""Reproduce the 2024 note figures. Rebuild the score fields from the FLC files with --images."""
import argparse
import os
from pathlib import Path
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

from forecast import HERE, DATA, product, project
from native import aggregate, detector, ANGLE

V = ["icxa01", "idaq01", "idnt04", "idnt54", "if6w01", "if6w02"]
DATES = ["25 Dec 2015", "13 Feb 2017", "17 May 2018", "3 Jul 2018", "15-16 May 2024", "14 Jul 2024"]
Y, X = np.mgrid[-16:17, -16:17] * .02
BLUE, RUST, GRAY = "#1557a0", "#a23f14", "#53606d"
plt.rcParams.update({"font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
                     "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
                     "font.size": 10, "xtick.labelsize": 9, "pdf.fonttype": 42,
                     "axes.linewidth": .65, "xtick.major.width": .65})


def fields(images):
    from astropy.io import fits
    from astropy.wcs import WCS

    old = pd.read_csv(DATA / "per-frame.csv")
    old = old[(old.model == "direct") & (old.which == "full")].groupby("visit").jd.mean()
    xy = project(old.loc[V[:4]].to_numpy())["F6"]
    panels = {}
    for (e, n), visit in zip(xy, V[:4]):
        with np.load(DATA / "maps" / f"seek-{visit}.npz") as f:
            a, b = f["u"]
            s = (e - X) * a + (n + Y) * b
            p = (n + Y) * a - (e - X) * b
            j, i = (p + 1.6) / .02, (s - f["s0"]) / .02
            panels[visit] = map_coordinates(f["z"].astype(float), [j, i], order=1, cval=np.nan)
    exposures = pd.read_csv(HERE / "exposures.csv")
    d = pd.read_csv(HERE / "detector.csv")
    kept = d[(d.track == "F6") & (d.brightest <= 8)]
    raw = exposures.merge(kept[["east", "north", "obs_id"]], on="obs_id", validate="1:1")
    for visit in V[4:]:
        scores = []
        for r in raw[raw.visit == visit].itertuples():
            with fits.open(product(images, r)) as hd:
                wcs = WCS(hd[1].header, hd)
                x, y = wcs.all_world2pix(r.ra + (r.east - X.ravel()) / (3600 * np.cos(np.deg2rad(r.dec))),
                                        r.dec + (r.north + Y.ravel()) / 3600, 0, tolerance=1e-6)
                z = detector(hd[1].data, hd[3].data, x, y, r.sd)[0]
                scores.append(z.reshape(X.shape))
        panels[visit] = aggregate(np.array(scores))
    np.savez_compressed(HERE / "fields.npz", **{k: v.astype("f4") for k, v in panels.items()})


def images_figure():
    fig, axes = plt.subplots(2, 3, figsize=(5.65, 3.86))
    fig.subplots_adjust(left=.025, right=.9, bottom=.018, top=.93, hspace=.23, wspace=.06)
    z = np.load(HERE / "fields.npz")
    labels = ["E", "K", "g", "", "", ""]
    for ax, visit, date, label in zip(axes.ravel(), V, DATES, labels):
        im = ax.imshow(z[visit], cmap=plt.get_cmap("gray_r").with_extremes(bad="#edac7a"),
                       origin="lower", extent=[-.33, .33, -.33, .33],
                       interpolation="nearest", vmin=-2, vmax=6)
        ax.add_patch(plt.Circle((0., 0.), .10, edgecolor="#0085ad", fill=False, lw=1.1))
        ax.set(xticks=[], yticks=[])
        ax.set_title(date + (f"  ({label})" if label else ""), pad=3.5, fontsize=10)
        if visit == V[0]:
            ax.plot([-.28, -.08], [-.265, -.265], color=RUST, lw=1.65)
    fig.colorbar(im, cax=fig.add_axes([.927, .115, .022, .73]), ticks=[-2, 0, 2, 4, 6])
    fig.savefig(HERE / "sequence.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def contrast_figure():
    d = pd.read_csv(HERE / "detector.csv")
    q = d[d.track == "F6"]
    a = np.load(HERE / "native.npz")
    z, peak = a["scores"].astype(float), a["brightest"]
    fig, axes = plt.subplots(1, 2, figsize=(6.15, 2.45), sharey=True)
    fig.subplots_adjust(left=.095, right=.975, bottom=.206, top=.865, wspace=.12)
    for ax, mask in zip(axes, [False, True]):
        groups = []
        away = np.ones(len(ANGLE), dtype=bool)
        for _, f in q.groupby("visit"):
            h = z[f.index]
            if mask:
                h = np.where(peak[f.index] > 8., np.nan, h)
            groups.append(aggregate(h))
            away &= 2 * np.hypot(f.east.mean(), f.north.mean()) * np.sin(.5 * ANGLE) > .3
        x, y = groups
        good = away & np.isfinite(x + y)
        ax.axhline(0, color="#d5dae0", lw=.65, zorder=-1)
        ax.axvline(0, color="#d5dae0", lw=.65, zorder=-1)
        ax.scatter(x[good], y[good], s=4, c="#707e89", edgecolors="none", alpha=.5)
        high = good & (x + y >= x[0] + y[0])
        ax.scatter(x[high], y[high], s=15, color=RUST, lw=.5, marker="x")
        grid = np.linspace(-7, 9)
        ax.plot(grid, x[0] + y[0] - grid, color=BLUE, lw=.75, ls="--")
        ax.scatter(x[0], y[0], s=34, color=BLUE, marker="D", edgecolors="white", lw=.6)
        ax.set(xlabel="May score", xlim=(-5, 8), ylim=(-5, 9), xticks=[-4, -2, 0, 2, 4, 6, 8])
        ax.set_title(("Bright pixels screened" if mask else "All usable exposures"), pad=5, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        print("Comparison range", x[good].min(), x[good].max(), y[good].min(), y[good].max())
    axes[0].set_ylabel("July score")
    fig.savefig(HERE / "controls.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", type=Path, help="directory with the 42 reference FLC products")
    args = parser.parse_args()
    if args.images:
        from shutil import copyfile
        images = args.images.resolve()
        start = Path.cwd()
        sys.path.insert(0, str(HERE.parent / "code"))
        with tempfile.TemporaryDirectory() as work:
            try:
                os.chdir(work)
                Path("gibbs").mkdir()
                for p in DATA.glob("*.csv*"):
                    copyfile(p, Path("gibbs") / p.name)
                fields(images)
            finally:
                os.chdir(start)
    images_figure()
    contrast_figure()
