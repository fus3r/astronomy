"""Apply the release-v1 Hubble fits to the night of 26 August 2014. No Keck positions enter."""
import csv
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd
from astropy.time import Time

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
TIMES = ["2014-08-26T06:20:00", "2014-08-26T10:00:00", "2014-08-26T13:40:00"]


def calculate(work):
    data = PAPER / "data"
    root = work / "gibbs"
    root.mkdir()
    for path in data.glob("*.*"):
        shutil.copyfile(path, root / path.name)
    for path in (data / "maps").glob("*.npz"):
        with np.load(path) as f:
            np.savez(root / path.name, **{k: f[k].astype("f4") if k == "z" else f[k] for k in f.files})
    os.chdir(work)
    sys.path.insert(0, str(PAPER / "code"))
    import gibforecast as model

    fit, measurements = model.positions()
    final = json.loads((root / "final.json").read_text())
    joint = final["all seven"]
    mu = model.GK * joint["density"] * 1e9 * model.V
    geo = fit.g.observer(Time(TIMES, format="isot", scale="utc").jd)
    projection = geo["plane"].reshape(-1, 6)
    points = {}
    for key in model.MAIN + ["F4"]:
        obs = {v: x for v, (x, _) in measurements[key].items()}
        sigma = {v: model.err(s) for v, (_, s) in measurements[key].items()}
        t = model.day(final["body F4"]["date"]) if key == "F4" else joint["t"]
        points[key] = model.solve((key, obs, sigma, t, mu, projection))[4].reshape(-1, 2)

    # B and C only flag nearby light. As in the original HST linking fit, use
    # their linearized orbits with the weak velocity prior, without primary gravity.
    base, _, tracks = model.gibpredict.tracks()
    for key, sigma in (("B", .012), ("C", .030)):
        result = model.gibchain.fit(base, tracks[key], sigma)
        state = base.g.initial(result["t"]) @ result["v"]
        points[key] = geo["plane"] @ state

    faint = pd.read_csv(root / "final-search.csv")
    mask_o = ((faint.f15 + .19).abs() < .02) & ((faint.p15 - .12).abs() < .05)
    for i, row in enumerate(faint[(faint.Z > 6) & ~mask_o].itertuples(), start=1):
        v = np.array([row.vr, row.vt, row.vn])
        points[f"n{i}"] = geo["plane"] @ model.gibpull.fly(joint["t"], v, mu)
    points["primary"] = np.zeros((len(TIMES), 2))

    angle = np.deg2rad(252.2)
    axis = np.array([np.sin(angle), np.cos(angle)])
    normal = np.array([-axis[1], axis[0]])
    with (HERE / "predictions.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["utc", "track", "east", "north", "along", "across", "nearest", "gap"])
        for j, when in enumerate(TIMES):
            for k, path in points.items():
                xy = path[j]
                gap, name = min((np.linalg.norm(xy - p[j]), m) for m, p in points.items() if m != k)
                writer.writerow([when, k, *(f"{v:.5f}" for v in (*xy, xy @ axis, xy @ normal)),
                                 name, f"{gap:.5f}"])


if __name__ == "__main__":
    start = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            calculate(Path(tmp))
        finally:
            os.chdir(start)
