"""Post hoc brightness check at fixed Hubble positions. No fit to Keck peak positions."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
RADII = (0.08, 0.12, 0.16)
SHIFTS = (0., -1., -.6, .6, 1.)


def positions(times):
    import gibforecast as model

    joint = json.loads((DATA / "final.json").read_text())["all seven"]
    mu = model.GK * joint["density"] * 1e9 * model.V
    fit = model.gibpull.setup()["F"]
    projection = fit.g.observer(times)["plane"].reshape(-1, 6)
    points = {"P": np.zeros((len(times), 2))}
    measurements = pd.read_csv(DATA / "final-positions.csv")
    for key in ["A", "F2", "F3", "F5"]:
        rows = measurements[measurements.body == key]
        obs = {r.visit: np.array([r.e, r.n]) for r in rows.itertuples()}
        sigma = dict(zip(rows.visit, rows.error))
        points[key] = model.solve((key, obs, sigma, joint["t"], mu, projection))[4].reshape(-1, 2)
    faint = pd.read_csv(DATA / "final-search.csv")
    row, = faint[(faint.Z > 6) & (abs(faint.f15 - 1.46274) < .00001)].itertuples()
    v = np.array([row.vr, row.vt, row.vn])
    points["n7"] = (projection @ model.gibpull.fly(joint["t"], v, mu)).reshape(-1, 2)
    return points


def aperture(distance, value, good):
    sky = (distance > .22) & (distance < .34) & good
    if sky.sum() < 60 or not good[distance < .04].all():
        return {}
    background = np.median(value[sky])
    flux = {}
    for radius in RADII:
        inner = distance <= radius
        kept = inner & good
        count = inner.sum()
        if count >= .8 * np.pi * (radius / .04)**2 and kept.sum() >= .8 * count:
            flux[radius] = (value[kept].mean() - background) * count
    return flux


def measure(strips):
    import gibstrip

    gibstrip.folder = strips
    index = pd.read_csv(DATA / "exposures.csv")
    frames = pd.read_csv(DATA / "per-frame.csv")
    frames = frames[(frames.model == "direct") & (frames.which == "full")]
    frames = index[["visit", "obs_id"]].merge(frames, on=["obs_id", "visit"], validate="1:1")
    assert len(frames) == len(index) == 165
    points = positions(frames.jd.to_numpy())
    rows = []
    for frame in frames.itertuples():
        i = frame.Index
        science, dq, _, _, east, north = gibstrip.readstrip(frame.obs_id)
        clean = (dq == 0) & np.isfinite(science)
        axis = points["A"][i] / np.linalg.norm(points["A"][i])
        for name, xy in points.items():
            e, n = xy[i]
            near = (abs(east - e) < 1.36) & (abs(north - n) < 1.36)
            x, y = east[near] - e, north[near] - n
            value, good = science[near], clean[near]
            for shift in ((0.,) if name == "P" else SHIFTS):
                d = np.hypot(x - shift * axis[0], y - shift * axis[1])
                for radius, flux in aperture(d, value, good).items():
                    rows.append((frame.visit, frame.obs_id, name, e, n, radius, shift, flux))
    return pd.DataFrame(rows, columns=["visit", "obs_id", "track", "east", "north", "radius",
                                       "shift", "net_counts"])


def contrasts(table):
    pk = ["visit", "obs_id", "radius"]
    p = table[table.track == "P"][pk + ["net_counts"]].rename(columns={"net_counts": "nucleus"})
    t = table[table.track != "P"].merge(p, on=pk, validate="m:1")
    assert (t.nucleus > 0).all()
    t["percent"] = 100 * t.net_counts / t.nucleus
    grid = t.pivot(index=pk + ["track"], columns="shift", values="percent").reindex(columns=SHIFTS)
    sky = grid.drop(columns=0.)
    out = pd.DataFrame({"central": grid[0.], "nearby": sky.median(axis=1).where(sky.count(axis=1) >= 2)})
    out["difference"] = out.central - out.nearby
    return out[out.central.notna()]


def summary(table):
    return contrasts(table).groupby(["radius", "track"]).agg(
        n=("central", "size"), central=("central", "median"), paired=("difference", "count"),
        nearby=("nearby", "median"), difference=("difference", "median")
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", type=Path, help="work directory from ../rebuild_maps.py")
    args = parser.parse_args()
    path = HERE / "photometry.csv"
    if args.pixels:
        strips = (args.pixels / "gibbs" / "strip").resolve(strict=True)
        sys.path.insert(0, str(HERE.parent / "code"))
        start = Path.cwd()
        with tempfile.TemporaryDirectory() as work:
            try:
                os.chdir(work)
                Path("gibbs").mkdir()
                for p in DATA.glob("*.csv*"):
                    shutil.copyfile(p, Path("gibbs") / p.name)
                measure(strips).to_csv(path, index=False, float_format="%.8f")
            finally:
                os.chdir(start)
    print(summary(pd.read_csv(path)).round(4).to_string())


if __name__ == "__main__":
    main()
