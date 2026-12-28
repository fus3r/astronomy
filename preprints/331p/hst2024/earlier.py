"""Apply the 2024 detector statistic to the earlier F6 and O positions, including unfit visits."""
import argparse
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

from forecast import HERE, DATA, project
from measure import centers, ANGLE
from native import aggregate, detector, rank

TRACKS = ("F6", "O")


def frames():
    data = pd.read_csv(DATA / "exposures.csv")
    f = pd.read_csv(DATA / "per-frame.csv")
    return data.merge(f[(f.model == "direct") & (f.which == "full")],
                      on=["obs_id", "visit"], validate="1:1").sort_values("jd").reset_index(drop=True)


def image(row, strips):
    import gibpast

    _, (w, _, _), ranges = gibpast.rawhd(row.obs_id)
    with np.load(strips / (row.obs_id + ".npz")) as f:
        lo, hi = int(f["lo"]), int(f["hi"])
    # The archive cache retains complete rows spanning each extracted strip.
    x, y = w.all_world2pix(row.ra_deg, row.dec_deg, 0)
    x0, y0 = int(round(float(x))), int(round(float(y))) - lo
    sub = (slice(max(0, y0 - 230), y0 + 231), slice(x0 - 230, x0 + 231))
    raw = {}
    for name in ("SCI", "DQ"):
        h, start = ranges[name]
        stride = 4096 * (abs(h["BITPIX"]) // 8)
        block = gibpast.readpart(row.obs_id, start + lo * stride, start + hi * stride)
        kind = ">f4" if name == "SCI" else ">i2"
        raw[name] = np.frombuffer(block, dtype=kind).reshape(-1, 4096)[sub]
    im, flags = raw["SCI"], raw["DQ"]
    val = im[(flags == 0) & np.isfinite(im)]
    scatter = float(1.4826 * np.median(abs(val - np.median(val))))
    return w, im, flags, scatter, sub[1].start, sub[0].start + lo


def measure(directory):
    import gibpast

    gibpast.store = directory / "gibbs" / "parts"
    os.environ["REQUIRE_CACHED_331P"] = "1"
    table = frames()
    points = project(table.jd.to_numpy())
    rows, scores, peaks = [], [], []
    for r in table.itertuples():
        w, im, flags, sd, x0, y0 = image(r, directory / "gibbs" / "strip")
        for track in TRACKS:
            e, n = points[track][r.Index]
            east, north = centers(e, n)
            x, y = w.all_world2pix(r.ra_deg + east / (3600 * np.cos(np.deg2rad(r.dec_deg))),
                                    r.dec_deg + north / 3600, 0, tolerance=1.e-6)
            z, _, _, bright = detector(im, flags, x - x0, y - y0, sd)
            rows.append(dict(track=track, visit=r.visit, obs_id=r.obs_id, jd=r.jd,
                             east=e, north=n, score=z[0], brightest=bright[0]))
            scores.append(z)
            peaks.append(bright)
    pd.DataFrame(rows).to_csv(HERE / "earlier-frames.csv", index=False, float_format="%.8f")
    np.savez_compressed(HERE / "earlier.npz", scores=np.array(scores, dtype=np.float32),
                        brightest=np.array(peaks, dtype=np.float32))


def report():
    fitted = pd.read_csv(DATA / "final-positions.csv")
    included = set(zip(fitted.body, fitted.visit))
    records = []
    for period in ("earlier", "native"):
        ref = pd.read_csv(HERE / ("earlier-frames.csv" if period == "earlier" else "detector.csv"))
        with np.load(HERE / (period + ".npz")) as f:
            scores = f["scores"].astype(float)
            peaks = f["brightest"].astype(float)
        np.testing.assert_allclose(scores[:, 0], ref.score, rtol=1e-6, atol=1e-7)
        for (track, visit), part in ref[ref.track.isin(TRACKS)].groupby(["track", "visit"]):
            e, n = part.east.mean(), part.north.mean()
            radius = np.hypot(e, n)
            away = 2 * radius * np.sin(.5 * ANGLE) > .3
            z = scores[part.index]
            tested = aggregate(z)
            rejected = aggregate(np.where(peaks[part.index] > 8, np.nan, z))
            count, higher, _ = rank(tested, away)
            remain, higher2, _ = rank(rejected, away)
            half = len(part) // 2
            records.append(dict(track=track, visit=visit, jd=part.jd.mean(),
                                used_in_fit=(track, visit) in included, radius=radius,
                                frames=len(part), usable=np.isfinite(z[:, 0]).sum(),
                                score=tested[0], comparisons=count, at_least=higher,
                                first=float(aggregate(z[:half, 0])), second=float(aggregate(z[half:, 0])),
                                screened=rejected[0], screened_comparisons=remain,
                                screened_at_least=higher2))
    t = pd.DataFrame(records).sort_values(["track", "jd"])
    t.to_csv(HERE / "timeline.csv", index=False, float_format="%.8f")
    print(t[~t.used_in_fit][["track", "visit", "frames", "score", "at_least", "comparisons"]]
          .round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", type=Path, help="work directory from ../rebuild_maps.py")
    args = parser.parse_args()
    if args.pixels:
        directory = args.pixels.resolve()
        sys.path.insert(0, str(HERE.parent / "code"))
        start = Path.cwd()
        with tempfile.TemporaryDirectory() as work:
            try:
                os.chdir(work)
                Path("gibbs").mkdir()
                for p in DATA.glob("*.csv*"):
                    shutil.copyfile(p, Path("gibbs") / p.name)
                measure(directory)
            finally:
                os.chdir(start)
    report()
