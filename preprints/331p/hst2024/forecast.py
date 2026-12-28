"""Project the v1 solution into the Hubble visits of 2024. No fragment position from 2024 is fitted."""
import argparse
from hashlib import sha256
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


def project(times):
    import gibforecast as model

    final = json.loads((DATA / "final.json").read_text())
    joint = final["all seven"]
    mu = model.GK * joint["density"] * 1e9 * model.V
    fit = model.gibpull.setup()["F"]
    matrix = fit.g.observer(times)["plane"].reshape(-1, 6)
    points = {}
    tab = pd.read_csv(DATA / "final-positions.csv")
    for key in model.MAIN + ["F4"]:
        rows = tab[tab.body == key]
        obs = {r.visit: np.array([r.e, r.n]) for r in rows.itertuples()}
        sigma = dict(zip(rows.visit, rows.error))
        t = model.day(final["body F4"]["date"]) if key == "F4" else joint["t"]
        points[key] = model.solve((key, obs, sigma, t, mu, matrix))[4].reshape(-1, 2)
    faint = pd.read_csv(DATA / "final-search.csv")
    is_o = (abs(faint.f15 + .19) < .02) & (abs(faint.p15 - .12) < .05)
    for i, row in enumerate(faint[(faint.Z > 6) & ~is_o].itertuples(), 1):
        v = np.array([row.vr, row.vt, row.vn])
        points[f"n{i}"] = (matrix @ model.gibpull.fly(joint["t"], v, mu)).reshape(-1, 2)
    return points


def product(directory, row):
    path = directory / (row.obs_id + "_flc.fits")
    if sha256(path.read_bytes()).hexdigest() != row.sha256:
        raise ValueError(f"{path.name} differs from the 2024 reference product")
    return path


def coverage(frame, group, directory):
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(product(directory, frame)) as hd:
        w = WCS(hd[1].header, hd)
        ny, nx = hd[1].shape
        assert (ny, nx) == (512, 513)
        cosine = np.cos(np.deg2rad(frame.dec))
        # Verify the detector fits within the 18 arcsec circle before rejecting distant predictions.
        x = np.arange(nx)
        y = np.arange(ny)
        border_x = np.r_[x, x, np.zeros(ny), np.full(ny, nx - 1)]
        border_y = np.r_[np.zeros(nx), np.full(nx, ny - 1), y, y]
        ra, dec = w.all_pix2world(border_x, border_y, 0)
        edge = 3600 * np.hypot((ra - frame.ra) * cosine, dec - frame.dec)
        assert np.max(edge) < 18.
        near = group[group.distance < 18.]
        x, y = w.all_world2pix(frame.ra + near.east.to_numpy() / (3600 * cosine),
                             frame.dec + near.north.to_numpy() / 3600, 0, tolerance=1e-6)
        gap = np.minimum.reduce([x, y, nx - 1 - x, ny - 1 - y])
        return near.assign(x=x, y=y, margin=gap, covered=gap >= 10)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", type=Path, help="directory with 42 calibrated _flc.fits products")
    args = parser.parse_args()
    frames = pd.read_csv(HERE / "exposures.csv")
    start = Path.cwd()
    sys.path.insert(0, str(HERE.parent / "code"))
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            Path("gibbs").mkdir()
            for p in DATA.glob("*.csv*"):
                shutil.copyfile(p, Path("gibbs") / p.name)
            points = project(frames.jd.to_numpy())
        finally:
            os.chdir(start)
    rows = [frames[["visit", "obs_id"]].assign(track=k, east=xy[:, 0], north=xy[:, 1],
                                                distance=np.linalg.norm(xy, axis=1))
            for k, xy in points.items()]
    table = pd.concat(rows, ignore_index=True)
    table.to_csv(HERE / "predictions.csv", index=False, float_format="%.8f")
    if args.images:
        parts = [coverage(r, table[table.obs_id == r.obs_id], args.images) for r in frames.itertuples()]
        footprints = pd.concat(parts, ignore_index=True)
        footprints.to_csv(HERE / "coverage.csv", index=False, float_format="%.6f")
        print(footprints.groupby(["track", "visit"]).agg(
            {"east": "mean", "north": "mean", "margin": "min", "covered": "sum"}).round(4))


if __name__ == "__main__":
    main()
