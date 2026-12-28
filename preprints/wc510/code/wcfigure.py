"""Presentation of the native WFC3 data and the two shortest competing geometries."""

from pathlib import Path
import numpy as np, pandas as pd, sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
from scipy import ndimage as ndi
from astropy.time import Time
import matplotlib.dates as mdates

if "offline" in sys.argv:
    import twinreplay

    twinreplay.setup("finalstars")
from twingroup import dataset, Group, base
from twinorbit import calculate
from reconget import root


def median(visit):
    d = dataset(visit)
    g = Group(d, "full4")
    r = pd.read_csv(base / (visit + "-full4-groups.csv"))
    m = r[r.hyp == ("0.8" if visit == "ifm605" else "free")].iloc[0]
    v = np.r_[g.start, m.e / 40.0, m.nort / 40.0]
    fit = g.solve(v, 0.8) if visit == "ifm605" else g.solve(np.r_[v, m.ratio], None)
    offsets = fit.x[: g.N].reshape(len(d), -1)
    j, i = np.mgrid[-200:200:201j, 200:-200:201j]
    out = []
    for z, o in zip(d, offsets):
        dx, dy = np.einsum("ij,jkl->ikl", np.linalg.inv(z.mat), [i, j])
        _, _, a, _, q = z.stamp
        x = dx + o[0] + a.shape[1] // 2
        y = dy + o[1] + a.shape[0] // 2
        w = ndi.map_coordinates((q == 0).astype(float), [y, x], order=1)
        f = ndi.map_coordinates(np.where(q == 0, a, 0.0), [y, x], order=1)
        out.append(np.where(w > 0.75, f / np.maximum(w, 0.7) / z.m["t"], np.nan))
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        q = np.nanmedian(np.array(out), axis=0)
    return q


def tracks(d):
    t = d[d.visit != "if8h04"].sort_values("mjd")
    mjd = np.linspace(60982.0, 61040.0, 991)
    q = pd.DataFrame({c: np.interp(mjd, t.mjd, t[c]) for c in ("ra", "dec", "kmmas")})
    q["tdb"] = mjd + np.interp(mjd, t.mjd, t.tdb - t.mjd)
    a = (
        pd.read_csv(root / "final6-best.csv")
        .sort_values("loss")
        .drop_duplicates("model")
        .set_index("model")
    )
    v = calculate(a.loc[["T5", "T3"]], q)
    return Time(mjd, format="mjd").datetime, np.linalg.norm(v, axis=2)


def run():
    d = pd.read_csv(base / "final5-visits.csv")
    ink = "#172a43"
    soft = "#4a6074"
    rule = "#d8dfe6"
    blue = "#165e9c"
    warm = "#bc4d24"
    pale = "#e8f1fa"
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.labelcolor": ink,
            "xtick.color": soft,
            "ytick.color": soft,
            "text.color": ink,
            "font.family": "DejaVu Sans",
            "axes.spines.right": False,
            "axes.spines.top": False,
        }
    )
    lut = LinearSegmentedColormap.from_list(
        "stellar",
        [
            "#050f1e",
            "#102e4c",
            "#28587d",
            "#4d8fa8",
            "#b4d7d2",
            "#ffe8a6",
            "#fff7db",
            "#ffffff",
        ],
    )
    fig = plt.figure(figsize=(12, 7.9), facecolor="white")
    fig.text(0.044, 0.938, "The narrowing gap in 2014 WC510", weight="bold", size=22)
    fig.text(
        0.044,
        0.898,
        "Hubble recorded a change from 100 to 36 milliarcseconds in four days. Two very different orbits can explain it.",
        size=12,
        color=soft,
    )
    fig.text(
        0.957,
        0.945,
        "HST   /   WFC3   /   F350LP",
        color=blue,
        weight="bold",
        size=9,
        ha="right",
    )
    for k, row in d.iterrows():
        a = fig.add_axes([0.044 + 0.1842 * k, 0.560, 0.1778, 0.272])
        p = median(row.visit)
        a.imshow(
            np.arcsinh(np.maximum(p, 0.0) / 0.31),
            origin="lower",
            extent=(200, -200, -200, 200),
            vmin=0.0,
            vmax=4.8,
            cmap=lut,
        )
        a.set_axis_off()
        a.text(
            0.0,
            1.055,
            Time(row.mjd, format="mjd").strftime("%d %b %Y"),
            transform=a.transAxes,
            weight="bold",
            size=10,
        )
        a.text(
            0.96,
            0.915,
            f"{np.hypot(row.e, row.n):.1f} mas",
            color="white",
            ha="right",
            transform=a.transAxes,
            weight="bold",
            size=9,
        )
        if k == 0:
            a.plot([168, 68], [-164, -164], c="white", lw=2.0)
            a.text(168, -146, "100 mas", color="white", size=8, ha="left")
        if k == 4:
            a.text(
                0.047,
                0.06,
                "Reserved visit",
                transform=a.transAxes,
                ha="left",
                size=8.5,
                color="#ffe8a6",
            )
    fig.text(
        0.044,
        0.527,
        "Median of five or six exposures per visit, aligned on the fitted photocenter. North is up and east is left. The last image is elongated.",
        size=9,
        color=soft,
    )
    fig.add_artist(plt.Line2D([0.044, 0.956], [0.499, 0.499], lw=0.95, color=rule))
    fig.text(
        0.044, 0.445, "Two fits to the measured separations", weight="bold", size=13
    )
    fig.text(0.623, 0.445, "One occultation, two assignments", weight="bold", size=13)
    a = fig.add_axes([0.09, 0.171, 0.465, 0.218])
    t, v = tracks(d)
    for k, (color, label) in enumerate([(blue, "12.790 days"), (warm, "6.397 days")]):
        a.plot(
            t, v[k], color=color, lw=1.8, ls="-" if k == 0 else (0, (4, 2)), label=label
        )
    q = d.iloc[1:]
    a.errorbar(
        Time(q.mjd.to_numpy(), format="mjd").datetime,
        np.hypot(q.e, q.n),
        yerr=q.sigma,
        fmt="o",
        ms=6.2,
        mec="white",
        mew=0.8,
        c=ink,
        ecolor=ink,
        capsize=2,
        lw=1.3,
        zorder=6,
    )
    a.grid(axis="y", color=rule, lw=0.6)
    a.set_xlim(t.min(), t.max())
    a.set_ylim(0, 132)
    a.set_ylabel("Separation (mas)", fontsize=9.5)
    a.set_yticks(np.arange(0, 121, 30))
    a.set_xticks(
        Time([60983.0, 60997.0, 61011.0, 61025.0, 61039.0], format="mjd").datetime
    )
    a.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    a.tick_params(labelsize=9)
    a.spines[["left", "bottom"]].set_color(rule)
    a.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.428),
        ncols=2,
        fontsize=9.6,
    )
    a.text(
        0.98,
        0.94,
        "2025",
        size=8,
        ha="right",
        va="top",
        color=soft,
        transform=a.transAxes,
    )
    b = fig.add_axes([0.625, 0.197, 0.323, 0.196])
    b.set_aspect("equal")
    # Draw common shadow geometry to scale, using rounded offsets only.
    centers = np.array([[0, 0], [36.2, 11.05], [1.81, 15.79], [38.01, 26.84]])
    for i, j in [(0, 1), (2, 3), (0, 2), (1, 3)]:
        k = "-" if i == 0 else (0, (3, 3))
        b.plot(
            *centers[[i, j]].T,
            ls=k,
            color=blue if j - i == 1 else warm,
            lw=2.2 if i == 0 else 1.15,
            zorder=0,
        )
    for j, (x, y) in enumerate(centers):
        b.add_patch(
            Circle(
                (x, y),
                3.75,
                ec=ink if j < 3 else "#8193a6",
                lw=1.4,
                fc=pale if j < 3 else "white",
                ls="-" if j < 3 else "--",
            )
        )
        b.text(
            x,
            y,
            str(j + 1) if j < 3 else "?",
            fontsize=9,
            weight="bold",
            va="center",
            ha="center",
        )
    b.set_xlim(47, -13)
    b.set_ylim(-6, 32.5)
    b.text(19.0, 2.0, "38 mas", ha="center", color=blue, weight="bold", size=9)
    b.text(-3, 7.0, "16 mas", ha="left", color=warm, weight="bold", size=9)
    b.set_axis_off()
    fig.text(
        0.624,
        0.164,
        "Three shadow positions were detected in 2018.",
        color=soft,
        size=9,
    )
    fig.text(
        0.624,
        0.136,
        "The fourth is inferred. Either solid edge could",
        color=soft,
        size=9,
    )
    fig.text(
        0.624,
        0.108,
        "represent the two bodies crossing the same star.",
        color=soft,
        size=9,
    )
    fig.add_artist(plt.Line2D([0.044, 0.956], [0.067, 0.067], lw=0.95, color=rule))
    fig.text(
        0.044,
        0.028,
        "HST programs 17524 and 18005   •   RECON light curves from Leiva et al. (2020)   •   Relative angles in milliarcseconds",
        size=8.2,
        color=soft,
    )
    fig.text(
        0.956, 0.028, "PROVISIONAL", color=blue, weight="bold", size=8.3, ha="right"
    )
    fig.savefig(root / "wc510.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    run()
