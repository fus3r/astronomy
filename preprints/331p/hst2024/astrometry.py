"""Explore the effect of 2024 centroids on E-K. The original tests use no fitted offset."""
import argparse
from itertools import product
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

from forecast import HERE, DATA, product as check_product
from measure import dataset

VISITS = ("if6w01", "if6w02")


def extract(images):
    import gibimage
    import gibnative

    gibimage.images = images
    d = dataset()
    for v in VISITS:
        items = d[(d.visit == v) & (d.track == "F6")]
        east, north = items.east.mean(), items.north.mean()
        frames = []
        for r in items.itertuples(index=False):
            check_product(images, r)
            w, z, er, ok, _ = gibimage.pull(r.obs_id)
            core = gibnative.core(w, z, ok, r)
            info = r._asdict() | core | dict(de=r.east - east, dn=r.north - north)
            t = next(pd.DataFrame([info]).itertuples(index=False))
            frames.append(gibnative.Frame(t, w, z, ok, er))
        cutout = gibnative.pull_at(frames, np.array([east, north]))
        np.savez_compressed(HERE / f"F6-{v}.npz", **cutout)


def measure():
    import gibnative

    d = pd.read_csv(HERE / "detector.csv")
    fits = []
    for v in VISITS:
        with np.load(HERE / f"F6-{v}.npz") as f:
            patch = dict(f)
        rows = d[(d.visit == v) & (d.track == "F6")]
        assert rows.jd.is_monotonic_increasing and len(rows) == len(patch["z"])
        for sample in ("all", "screened"):
            keep = rows.brightest.to_numpy() <= 8 if sample == "screened" else np.ones(len(rows), bool)
            subset = gibnative.trim(patch, keep)
            for style in range(4):
                result = gibnative.fit(subset, style=style)
                de, dn = 1000 * (np.array([result["e"], result["n"]]) - patch["cen"])
                fits.append(dict(visit=v, sample=sample, frames=keep.sum(), style=style,
                                 de_mas=de, dn_mas=dn, boundary=max(abs(de), abs(dn)) > 62.99,
                                 **result))
    table = pd.DataFrame(fits)
    table.to_csv(HERE / "astrometry.csv", index=False, float_format="%.8f")
    return table


def omissions(fits):
    import gibchain
    import gibpredict
    import gibsix
    import linkcheck

    model, _, _ = gibpredict.tracks()
    _, _, tab = gibsix.setup()
    epochs = {"15": ("E", linkcheck.S15), "17": ("K", linkcheck.S17), "18": ("g", linkcheck.S18)}
    data = dataset()
    nominal = {v: data[(data.visit == v) & (data.track == "F6")][["east", "north"]]
               .mean().to_numpy() for v in VISITS}

    def refit(omit, add):
        retained = [(k, entry[0]) for k, entry in epochs.items() if k != omit]
        obs = linkcheck.positions(retained, tab) | add
        trial = gibchain.fit(model, obs, sig=.020)
        name, pool = epochs[omit]
        dist = {}
        for label in pool:
            dr = [trial["pred"][model.V.index(v)] - xy[0] for v, xy in tab[omit, label].items()]
            dist[label] = np.mean(np.sum(np.square(dr), axis=1))**.5
        order = sorted(dist, key=dist.get)
        return dict(year="20" + omit, target=name, nearest=order[0],
                    rank=order.index(name) + 1, rms=dist[name])

    results = []
    for key in epochs:
        for sample, points in [("original", {}), ("predictions_only", nominal)]:
            results.append(dict(sample=sample, style="", included="+".join(points), **refit(key, points)))
        for (sample, style), f in fits.groupby(["sample", "style"]):
            observed = {r.visit: np.array([r.e, r.n]) for r in f.itertuples()}
            for visits in ((VISITS[0],), (VISITS[1],), VISITS):
                points = {v: observed[v] for v in visits}
                results.append(dict(sample=sample, style=style, included="+".join(points),
                                    **refit(key, points)))
    table = pd.DataFrame(results)
    table.to_csv(HERE / "omissions.csv", index=False, float_format="%.8f")
    print(table[(table.year == "2017") & (table["style"].isin(["", 0]))].to_string(index=False))
    # This grid is a geometric sensitivity analysis. It is not a probability model for the centroids.
    rows = []
    for offsets in product(np.linspace(-63, 63, 5), repeat=4):
        delta = np.reshape(offsets, (2, 2)) * .001
        points = {v: nominal[v] + dv for v, dv in zip(VISITS, delta)}
        rows.append(dict(may_e=offsets[0], may_n=offsets[1], july_e=offsets[2], july_n=offsets[3],
                         **refit("17", points)))
    grid = pd.DataFrame(rows)
    grid.to_csv(HERE / "geometry-grid.csv", index=False, float_format="%.8f")
    print("Nearest labels over the fit boxes", grid.nearest.value_counts().to_dict())
    print("RMS to K, min, median and max", grid.rms.quantile([0, .5, 1]).round(5).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", type=Path, help="rebuild the F6 detector cutouts from the FLC products")
    args = parser.parse_args()
    start = Path.cwd()
    images = args.images.resolve() if args.images else None
    sys.path.insert(0, str(HERE.parent / "code"))
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            Path("gibbs").mkdir()
            for p in DATA.glob("*.csv*"):
                shutil.copyfile(p, Path("gibbs") / p.name)
            if images:
                extract(images)
            omissions(measure())
        finally:
            os.chdir(start)
