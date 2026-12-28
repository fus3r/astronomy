"""Fixed-position detector check selected after inspection of the masked 2024 stacks."""
import argparse
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd

from forecast import HERE, product
from measure import ANGLE, TARGETS, centers, dataset


def weights(template, mask):
    count = mask.sum(1)
    average = (template * mask).sum(1) / np.maximum(count, 1)
    w = (template - average[:, None]) * mask
    return w, (w*w).sum(1)


def detector(science, dq, x, y, sigma):
    jj, ii = np.mgrid[-6:7, -6:7].reshape(2, 1, -1)
    xx = np.rint(x).astype(int)[:, None] + ii
    yy = np.rint(y).astype(int)[:, None] + jj
    distance = np.hypot(xx - x[:, None], yy - y[:, None])
    ny, nx = science.shape
    inside = (xx >= 0) & (xx < nx) & (yy >= 0) & (yy < ny)
    ix = yy.clip(0, ny-1), xx.clip(0, nx-1)
    value = science[ix].astype(float)
    aperture = distance <= 6.
    valid = aperture & inside & (dq[ix] == 0) & np.isfinite(value)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # displaced apertures off the chip
        sky = np.nanmedian(np.where(valid & (distance >= 4.), value, np.nan), axis=1)
    residual = np.where(valid, (value - sky[:, None]) / sigma, 0)
    template = np.exp(-.5 * (distance / 1.2)**2)
    w, power = weights(template, valid)
    _, reference = weights(template, aperture)
    retained = power / reference
    fraction = valid.sum(1) / aperture.sum(1)
    keep = (retained >= .5) & (fraction >= .6) & np.isfinite(sky)
    score = np.sum(w * np.clip(residual, -5., 5.), axis=1) / np.sqrt(np.maximum(power, 1.e-10))
    peak = np.max(np.where(valid & (distance < 2.5), residual, -np.inf), axis=1)
    return np.where(keep, score, np.nan), retained, fraction, np.where(np.isfinite(peak), peak, np.nan)


def read_images(directory):
    frames = dataset()
    rows, scores, peaks = [], [], []
    for _, tracks in frames.groupby("obs_id", sort=False):
        first = tracks.iloc[0]
        with fits.open(product(directory, first)) as hd:
            wcs = WCS(hd[1].header, hd)
            science, dq = hd[1].data, hd[3].data
            for r in tracks.itertuples():
                east, north = centers(r.east, r.north)
                x, y = wcs.all_world2pix(r.ra + east / (3600 * np.cos(np.deg2rad(r.dec))),
                                       r.dec + north / 3600, 0, tolerance=1.e-6)
                z, power, fraction, peak = detector(science, dq, x, y, r.sd)
                rows.append(dict(track=r.track, visit=r.visit, obs_id=r.obs_id, jd=r.jd,
                                 east=r.east, north=r.north, x=x[0], y=y[0],
                                 power=power[0], fraction=fraction[0], score=z[0], brightest=peak[0]))
                scores.append(z)
                peaks.append(peak)
    pd.DataFrame(rows).to_csv(HERE / "detector.csv", index=False, float_format="%.8f")
    np.savez_compressed(HERE / "native.npz", scores=np.array(scores, dtype=np.float32),
                        brightest=np.array(peaks, dtype=np.float32))


def aggregate(scores):
    count = np.isfinite(scores).sum(0)
    z = np.nansum(scores, axis=0) / np.sqrt(np.maximum(1, count))
    return np.where(2 * count >= len(scores), z, np.nan)


def rank(z, outside):
    valid = np.isfinite(z) & outside
    count = int(valid.sum())
    if not np.isfinite(z[0]):
        return count, np.nan, np.nan
    higher = int((z[valid] >= z[0]).sum())
    return count, higher, (1 + higher) / (1 + count)


def sensitivity(d, scores, peaks):
    # Both diagnostics were added after seeing the fixed-position results.
    # Treat a large positive pixel near the center in exactly the same way at all rotations.
    rows = []
    for name in TARGETS:
        group = d[d.track == name]
        for rule in ("omit_bright", "median"):
            parts, away = [], []
            for v, f in group.groupby("visit"):
                z = scores[f.index]
                if rule == "omit_bright":
                    z = np.where(peaks[f.index] > 8, np.nan, z)
                n = np.isfinite(z).sum(0)
                value = aggregate(z)
                if rule == "median":
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", RuntimeWarning)
                        value = np.where(n * 2 >= len(f), np.sqrt(n) * np.nanmedian(z, axis=0), np.nan)
                radius = np.hypot(f.east.mean(), f.north.mean())
                away.append(2 * radius * np.sin(.5 * ANGLE) > .3)
                parts.append(value)
                count, higher, tail = rank(value, away[-1])
                rows.append(dict(track=name, rule=rule, visit=v, used=n[0], score=value[0],
                                 comparisons=count, at_least=higher, tail=tail))
            if len(parts) == 2:
                joint = (parts[0] + parts[1]) / np.sqrt(2)
                count, higher, tail = rank(joint, np.logical_and.reduce(away))
                rows.append(dict(track=name, rule=rule, visit="joint", used=None, score=joint[0],
                                 comparisons=count, at_least=higher, tail=tail))
    pd.DataFrame(rows).to_csv(HERE / "diagnostics.csv", index=False, float_format="%.8f")


def analyze():
    d = pd.read_csv(HERE / "detector.csv")
    archive = np.load(HERE / "native.npz")
    scores = archive["scores"].astype(float)
    peaks = archive["brightest"].astype(float)
    sensitivity(d, scores, peaks)
    np.testing.assert_allclose(scores[:, 0], d.score, rtol=1e-6, atol=1e-7)
    visits, orbits, trials = [], [], []
    for name in TARGETS:
        group = d[d.track == name]
        whole, exclusion = [], []
        for v, f in group.groupby("visit"):
            assert f.jd.is_monotonic_increasing and len(f) in (28, 14)
            z = scores[f.index]
            combined = aggregate(z)
            radius = np.hypot(f.east.mean(), f.north.mean())
            away = 2 * radius * np.sin(.5 * ANGLE) > .3
            whole.append(combined)
            exclusion.append(away)
            count, higher, tail = rank(combined, away)
            deletions = [aggregate(np.delete(z[:, 0], i)) for i in range(len(f))]
            visits.append(dict(track=name, visit=v, used=int(np.isfinite(z[:, 0]).sum()),
                               score=combined[0], comparisons=count, at_least=higher, tail=tail,
                               deletions=np.isfinite(deletions).sum(), drop_one_min=np.nanmin(deletions),
                               drop_one_max=np.nanmax(deletions)))
            for start in range(0, len(f), 7):
                block = slice(start, start + 7)
                assert np.ptp(f.jd.to_numpy()[block]) < .04
                orbits.append(dict(track=name, visit=v, orbit=start // 7 + 1,
                                   used=np.isfinite(z[block, 0]).sum(),
                                   score=float(aggregate(z[block, 0])),
                                   rest=float(aggregate(np.delete(z[:, 0], block)))))
        both = np.sum(whole, axis=0) / np.sqrt(len(whole))
        joint = np.logical_and.reduce(exclusion)
        count, higher, tail = rank(both, joint)
        trials.append(dict(track=name, visits=len(whole), score=both[0], comparisons=count,
                           at_least=higher, tail=tail))
    for label, rows in [("visits", visits), ("orbits", orbits), ("ranks", trials)]:
        table = pd.DataFrame(rows)
        table.to_csv(HERE / f"native-{label}.csv", index=False, float_format="%.8f")
        print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", type=Path, help="directory with the 42 reference FLC products")
    args = parser.parse_args()
    if args.images:
        read_images(args.images)
    analyze()
