"""Apply the 2024 two-visit position test recorded in PLAN.md."""
import argparse
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

from forecast import HERE, product

STEP = .04
SIDE = 300
TARGETS = ("F6", "O", "n1", "n9", "n4")
PARTS = ("all", "first", "second")
ANGLE = np.deg2rad(np.arange(720) * .5)
N, E = np.mgrid[-SIDE:SIDE+1, -SIDE:SIDE+1] * STEP
R = np.hypot(E, N)


def dataset():
    frames = pd.read_csv(HERE / "exposures.csv")
    points = pd.read_csv(HERE / "predictions.csv")
    cover = pd.read_csv(HERE / "coverage.csv")
    return frames.merge(points, on=["visit", "obs_id"]).merge(
        cover[cover.covered][["obs_id", "track"]], on=["obs_id", "track"]
    ).sort_values("jd")


def filtered(z, ok):
    sky = ndi.gaussian_filter(ok * z, 4.) / np.maximum(.2, ndi.gaussian_filter(ok.astype(float), 4.))
    val = ndi.gaussian_filter((z - sky) * ok, 1.05)
    good = ok & (ndi.gaussian_filter(ok.astype(float), 1.05) > .90)
    return val, good


def map_scores(stack, frames, e, n, noise=None):
    import gibimage

    ring = (np.abs(R - np.hypot(e, n)) <= .5) & (np.hypot(E - e, N - n) > .30)
    maps = {}
    half = len(stack) // 2
    for part, slc in zip(PARTS, (slice(None), slice(half), slice(half, None))):
        z, ok, _ = gibimage.combine(stack[slc], frames.iloc[slc])
        val, good = filtered(z, ok)
        sample = val[good & ring]
        center, width = np.median(sample), gibimage.mad(sample)
        if noise is not None:
            noise[part] = (center, width)
        maps[part] = np.where(good, (val - center) / width, np.nan)
    return maps


def centers(e, n):
    c = np.cos(ANGLE)
    s = np.sin(ANGLE)
    return c * e - s * n, s * e + c * n


def windows(maps, e, n):
    x, y = centers(e, n)
    rr, cc = np.mgrid[-3:4, -3:4].reshape(2, 1, -1)
    i = np.rint(x[:, None] / STEP).astype(int) + SIDE + cc
    j = np.rint(y[:, None] / STEP).astype(int) + SIDE + rr
    dx, dy = E[j, i] - x[:, None], N[j, i] - y[:, None]
    within = np.hypot(dx, dy) <= .10
    score = maps["all"][j, i]
    valid = within & np.isfinite(score)
    good = valid.sum(1) >= .9 * within.sum(1)
    best = np.where(valid, score, -np.inf).argmax(1)
    index = np.arange(len(ANGLE)), best
    yy, xx = j[index], i[index]
    near = score[:, 24]  # central cell of the seven by seven window
    any_valid = valid.any(1)
    out = pd.DataFrame(dict(degrees=np.arange(len(ANGLE)) * .5, separation=np.hypot(x - e, y - n),
                            sites=within.sum(1), usable=valid.sum(1), valid=good, central=near,
                            de=np.where(any_valid, dx[index], np.nan),
                            dn=np.where(any_valid, dy[index], np.nan)))
    for part in PARTS:
        # Keep what can be measured at partial windows for inspection. Only valid
        # windows enter the planned score, including at the target itself.
        out[part] = np.where(any_valid, maps[part][yy, xx], np.nan)
    return out


def evaluate(rotations, key):
    groups = [part.sort_values("degrees").reset_index(drop=True)
              for _, part in rotations[rotations.track == key].groupby("visit")]
    assert len(groups) == (1 if key == "n4" else 2)
    valid = np.logical_and.reduce([g.valid & (g.separation > .3) for g in groups])
    score = sum(g["all"].to_numpy() for g in groups) / np.sqrt(len(groups))
    count = int(valid.sum())
    if not all(g.loc[0, "valid"] for g in groups):
        return dict(track=key, visits=len(groups), score=np.nan, rotations=count,
                    at_least=np.nan, tail=np.nan, visit_check=None, half_check=None,
                    outcome="insufficient coverage")
    greater = int(np.sum(score[valid] >= score[0]))
    rank = (1 + greater) / (1 + count)
    both = all(g.loc[0, "all"] >= 3 for g in groups)
    parts = np.array([g.loc[0, ["first", "second"]].to_numpy(float) for g in groups])
    halves = bool((parts > 0).all()) if np.isfinite(parts).all() else None
    passed = len(groups) == 2 and both and halves and rank <= .01 and count >= 300
    return dict(track=key, visits=len(groups), score=score[0], rotations=count,
                at_least=greater, tail=rank, visit_check=both, half_check=halves,
                outcome=("one visit" if len(groups) < 2 else "pass" if passed else "miss"))


def run(images, cache):
    import gibimage

    gibimage.images = images
    d = dataset()
    for r in d.drop_duplicates("obs_id").itertuples():
        product(images, r)
    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    results = []
    for key in TARGETS:
        for visit, f in d[d.track == key].groupby("visit"):
            assert len(f) == {"if6w01": 28, "if6w02": 14}[visit]
            e, n = f.east.mean(), f.north.mean()
            f = f.assign(de=f.east - e, dn=f.north - n)
            stack = np.stack([gibimage.resample(t, side=SIDE, scale=STEP) for t in f.itertuples()])
            maps = map_scores(stack, f, e, n)
            if cache:
                np.save(cache / f"{key}-{visit}.npy", stack)
            w = windows(maps, e, n).assign(track=key, visit=visit)
            print(key, visit, w.iloc[0][["central", "all", "first", "second", "de", "dn"]]
                  .to_numpy(float).round(3), flush=True)
            results.append(w)
    pd.concat(results, ignore_index=True).to_csv(HERE / "rotations.csv", index=False,
                                                  float_format="%.8f")


def report():
    table = pd.read_csv(HERE / "rotations.csv")
    outcomes = pd.DataFrame([evaluate(table, k) for k in TARGETS])
    print(outcomes.to_string(index=False))
    outcomes.to_csv(HERE / "outcomes.csv", index=False, float_format="%.8f")
    subset = table[table.degrees == 0][
        ["track", "visit", "sites", "usable", "valid", "central", "all", "first", "second", "de", "dn"]]
    subset.to_csv(HERE / "visits.csv", index=False, float_format="%.8f")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", type=Path, help="directory with the 42 reference FLC products")
    parser.add_argument("--cache", type=Path, help="save resampled arrays for sensitivity tests")
    args = parser.parse_args()
    if args.images:
        start = Path.cwd()
        images = args.images.resolve()
        cache = args.cache.resolve() if args.cache else None
        sys.path.insert(0, str(HERE.parent / "code"))
        with tempfile.TemporaryDirectory() as work:
            try:
                os.chdir(work)
                run(images, cache)
            finally:
                os.chdir(start)
    report()
