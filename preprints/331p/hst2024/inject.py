"""Approximate injection and recovery on the registered 2024 images, one source at a time."""
import argparse
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

from measure import HERE, PARTS, SIDE, STEP, TARGETS, centers, dataset, filtered, map_scores

# The search reaches three grid steps and the two filters reach 16 and four steps.
CUT = 24
Y, X = np.mgrid[-CUT:CUT+1, -CUT:CUT+1]


def template(stack, frames):
    import gibimage

    # A small drift of the primary (<1 grid cell) remains in each registered stack.
    # Align it before estimating a single shape for this visit.
    y, x = np.mgrid[-10:11, -10:11]
    r = np.hypot(y, x)
    stamps = []
    for image, row in zip(stack, frames.itertuples()):
        grid = [SIDE + y - (row.north - frames.north.mean()) / STEP,
                SIDE + x - (row.east - frames.east.mean()) / STEP]
        ok = np.isfinite(image)
        w = ndi.map_coordinates(ok.astype(float), grid, order=1)
        z = ndi.map_coordinates(np.where(ok, image, 0), grid, order=1)
        stamps.append(np.where(w > .75, z / np.maximum(w, .01), np.nan))
    z, ok, _ = gibimage.combine(np.array(stamps), frames)
    sky = np.median(z[ok & (r >= 8)])
    psf = np.where(ok & (r <= 7), np.maximum(0., z - sky), 0.)
    assert psf.sum() > 0
    return psf


def assess(patch, frames, noise, window):
    import gibimage

    half = len(patch) // 2
    scores = []
    for part, slc in zip(PARTS, (slice(None), slice(half), slice(half, None))):
        z, ok, _ = gibimage.combine(patch[slc], frames.iloc[slc])
        value, good = filtered(z, ok)
        med, sd = noise[part]
        scores.append(np.where(good, (value - med) / sd, np.nan))
    valid = np.isfinite(scores[0]) & window
    if valid.sum() < .9 * window.sum():
        return np.nan, np.nan, np.nan
    i = np.where(valid, scores[0], -np.inf).argmax()
    return tuple(s.flat[i] for s in scores)


def trial(cache, name, visit, frames, original, rng):
    stack = np.load(cache / f"{name}-{visit}.npy")
    e, n = frames.east.mean(), frames.north.mean()
    noise = {}
    map_scores(stack, frames, e, n, noise)
    psf = template(stack, frames)
    east, north = centers(e, n)
    t = frames.t.to_numpy()[:, None, None]
    for deg in range(5, 360, 5):
        row = original.loc[deg]
        if row.separation <= .30:
            continue
        x, y = east[2 * deg] / STEP, north[2 * deg] / STEP
        cx, cy = int(round(x)), int(round(y))
        patch = stack[:, SIDE + cy + Y, SIDE + cx + X]
        dx, dy = X + cx - x, Y + cy - y
        shape = ndi.map_coordinates(psf, [dy + 10, dx + 10], order=1)
        window = np.hypot(dx, dy) * STEP <= .10
        for frac in [0., .003, .006]:
            added = rng.poisson(t * frac * shape) / t if frac else 0.
            peak, first, second = assess(patch + added, frames, noise, window)
            if not frac:
                assert np.isfinite(peak) == row.valid
                if row.valid:
                    np.testing.assert_allclose([peak, first, second], [row["all"], row["first"],
                                               row["second"]], atol=1e-5, equal_nan=True)
            yield dict(track=name, visit=visit, degrees=deg, contrast=frac,
                       peak=peak, first=first, second=second)


def simulate(cache):
    d = dataset()
    rotations = pd.read_csv(HERE / "rotations.csv")
    rng = np.random.default_rng(17540)
    runs = []
    for name in TARGETS:
        for visit, f in d[d.track == name].groupby("visit"):
            original = rotations[(rotations.track == name) & (rotations.visit == visit)]
            runs.extend(trial(cache, name, visit, f, original.set_index("degrees"), rng))
            print(name, visit, "done", flush=True)
    pd.DataFrame(runs).to_csv(HERE / "injections.csv", index=False, float_format="%.8f")


def report():
    table = pd.read_csv(HERE / "injections.csv")
    rotations = pd.read_csv(HERE / "rotations.csv")
    rows = []
    for name in TARGETS:
        original = rotations[rotations.track == name]
        groups = [f.reset_index(drop=True) for _, f in original.groupby("visit")]
        valid = np.logical_and.reduce([g.valid & (g.separation > .3) for g in groups])
        control = sum(g["all"].to_numpy()[valid] for g in groups) / np.sqrt(len(groups))
        for frac, data in table[table.track == name].groupby("contrast"):
            total = windows = halves = passed = 0
            for _, trial_rows in data.groupby("degrees"):
                if len(trial_rows) != len(groups):
                    continue
                total += 1
                if not trial_rows.peak.notna().all():
                    continue
                windows += 1
                if not trial_rows[["first", "second"]].notna().all().all():
                    continue
                halves += 1
                if trial_rows.peak.min() < 3 or trial_rows[["first", "second"]].min().min() <= 0:
                    continue
                score = trial_rows.peak.sum() / np.sqrt(len(groups))
                tail = (1 + (control >= score).sum()) / (1 + len(control))
                passed += int(tail <= .01 and len(control) >= 300)
            rows.append(dict(track=name, visits=len(groups), contrast=frac, trials=total,
                             windows=windows, halves=halves, recovered=passed))
    out = pd.DataFrame(rows)
    print(out.to_string(index=False))
    out.to_csv(HERE / "sensitivity.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="directory written by measure.py --cache")
    args = parser.parse_args()
    if args.cache:
        start = Path.cwd()
        cache = args.cache.resolve()
        sys.path.insert(0, str(HERE.parent / "code"))
        with tempfile.TemporaryDirectory() as work:
            try:
                os.chdir(work)
                simulate(cache)
            finally:
                os.chdir(start)
    report()
