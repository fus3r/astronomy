"""Local background checks on the fixed ZTF and CATCH trajectories, after the holdout test."""

from pathlib import Path
import numpy as np, pandas as pd, sys
from scipy.interpolate import CubicSpline


def local(t, rows, g):
    import longphot as lp

    x, y, f, d = lp.load(t)
    valid = (
        (abs(f) < 4.8)
        & (d > max(3.2, t.fwhm * 1.5))
        & (x >= rows.lo.min())
        & (x < rows.hi.max())
    )
    x, y, f = x[valid], y[valid], f[valid]
    use = abs(y - np.interp(x, g.x, g.kick)) < 121.0
    x, y, f = x[use], y[use], f[use]
    if not len(x):
        return
    beta, sig, lag, kick, fast, square = CubicSpline(
        g.x, g[["beta", "sd", "lag", "kick", "fast", "square"]], axis=0
    )(x).T
    h = np.hypot(0.50 * t.fwhm, sig)
    flux = 0.22 * np.minimum(beta / 0.006, 16.0) ** 0.27 * t.ap * t.scale**2 / x
    # Cut the segment into short pieces, including detector intersections.
    j = np.searchsorted(rows.hi.to_numpy(), x, side="right")
    lo = np.maximum(t.lo, rows.lo.to_numpy())
    hi = np.minimum(t.hi, rows.hi.to_numpy())
    n = np.maximum(1, np.floor((hi - lo) / max(24.0, t.fwhm * 9.0) + 0.5).astype(int))
    good = (x >= lo[j]) & (x < hi[j])
    width = (hi - lo) / n
    cell = (np.cumsum(n) - n)[j] + np.floor((x - lo[j]) / width[j]).astype(int)
    k = np.repeat(np.arange(len(rows)), n)
    w = width[k]
    use = (hi - lo >= 0.20 * (rows.hi.to_numpy() - rows.lo.to_numpy()))[k]
    dim = len(k)
    height = np.hypot(t.fwhm * 0.50, rows.sd.to_numpy()[k])
    area = w * height / t.scale**2
    seg = rows.iloc[k].reset_index(drop=True)
    offsets = np.r_[0.0, -np.arange(12.0, 84.0, 6.0), np.arange(12.0, 84.0, 6.0)]
    for name, pred in (
        ("lag", lag),
        ("fast", fast),
        ("square", square),
        ("kick", kick),
    ):
        for off in offsets if name == "lag" else [0.0]:
            z = (y - pred - off) / h
            ok = good & (abs(z) < 9.0)
            u = z[ok]
            idx = cell[ok]
            v = f[ok]
            test = flux[ok] * np.exp(-0.5 * u * u) / (h[ok] * np.sqrt(2 * np.pi))

            def between(left, right):
                take = (u >= left) & (u < right)
                a = idx[take]
                total = np.bincount(a, minlength=dim)

                def average(data):
                    return np.bincount(a, data[take], minlength=dim) / np.maximum(
                        total, 1.0
                    )

                return (
                    total,
                    np.maximum(total, 1.0) ** (-1.0),
                    average(v),
                    average(test),
                )

            for scheme, half, low, high in [
                ("local", 1.5, 3.0, 6.0),
                ("narrow", 1.1, 2.1, 4.0),
                ("broad", 2.5, 4.0, 9.0),
            ]:
                if off and scheme != "local":
                    continue
                mid = between(-half, half)
                left = between(-high, -low)
                right = between(low, high)
                # Account for area lost to sources in each of the three apertures.
                keep = (
                    use
                    & (mid[0] >= 0.25 * 2.0 * half * area)
                    & (np.minimum(left[0], right[0]) >= 0.25 * (high - low) * area)
                )
                var = mid[1] + 0.25 * (left[1] + right[1])
                value = mid[2] - 0.5 * (left[2] + right[2])
                model = mid[3] - 0.5 * (left[3] + right[3])
                num = model * value / var
                den = model**2 / var
                groups = np.bincount(k[keep], minlength=len(rows))
                N = np.bincount(k[keep], num[keep], minlength=len(rows))
                W = np.bincount(k[keep], den[keep], minlength=len(rows))
                for i in np.flatnonzero(W > 0.0):
                    r = rows.iloc[i]
                    yield dict(
                        track=name,
                        scheme=scheme,
                        off=off,
                        tag=t.tag,
                        core=t.core,
                        night=t.night,
                        band=t.filtercode,
                        kmlo=r.kmlo,
                        beta=r.beta,
                        n=groups[i],
                        num=N[i],
                        den=W[i],
                    )


def measure(src):
    import longphot as lp

    d = pd.read_csv("paths" + src + ".csv")
    d = d[d.beta.between(0.012, 0.19, inclusive="left")]
    grid = pd.read_csv("grid" + src + ".csv.gz").groupby("tag")
    result = []
    for j, t in enumerate(lp.select(src)):
        rows = d[d.tag == t.tag].sort_values("lo")
        if len(rows):
            result.extend(local(t, rows, grid.get_group(t.tag)))
        if j % 35 == 0:
            print(j, len(result), flush=True)
    pd.DataFrame(result).to_csv("flanks" + src + "raw.csv.gz", index=False)


def analyze(src):
    d = pd.read_csv("flanks" + src + "raw.csv.gz")
    res = []
    for (model, scheme, off), g in d.groupby(["track", "scheme", "off"]):
        z = g.kmlo * 1.0e-6
        groups = {
            "near": (z >= 0.6) & (z < 1.0),
            "1m": (z >= 1) & (z < 2.0),
            "2m": (z >= 2) & (z < 3.0),
            "3m": (z >= 3) & (z < 4.0),
            "2to4": (z >= 2) & (z < 4.0),
            "main": g.beta < 0.112,
            "beyond": g.beta >= 0.112,
        }
        if off == 0 and scheme == "local" and model == "lag":
            for k in sorted(g.band.unique()):
                groups["2to4_" + k] = groups["2to4"] & (g.band == k)
            for k in sorted(g.night.str[:7].unique()):
                groups["2to4_" + k] = groups["2to4"] & g.night.str.startswith(k)
        for label, use in groups.items():
            s = g[use]
            if not len(s):
                continue
            u, v = s.groupby("night")[["num", "den"]].sum().values.T
            a, b = u.sum(), v.sum()
            q = dict(
                track=model,
                scheme=scheme,
                off=off,
                region=label,
                n=len(s),
                cells=s.n.sum(),
                cores=s.core.nunique(),
                dates=len(v),
                eff=b * b / (v @ v),
                positive=(u > 0).sum(),
                score=a / np.sqrt(b),
                amp=a / b,
            )
            if not off and len(v) > 1:
                sim = np.random.default_rng(20261227).multinomial(
                    len(v), np.ones(len(v)) / len(v), size=5000
                )
                q["lo"], q["hi"] = np.percentile((sim @ u) / (sim @ v), [2.5, 97.5])
                q["omitmin"] = np.min((a - u) / (b - v))
            res.append(q)
    f = pd.DataFrame(res)
    f.to_csv("flanks" + src + ".csv", index=False)
    z = f[(f.track == "lag") & (f.scheme == "local") & (f.off == 0)].copy()
    z["blank"] = z.region.map(f[f.off != 0].groupby("region").score.max())
    print(
        src,
        z[
            [
                "region",
                "dates",
                "positive",
                "score",
                "amp",
                "lo",
                "hi",
                "omitmin",
                "blank",
            ]
        ]
        .round(3)
        .to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    for src in sys.argv[1:]:
        if src in ["survey", "ztf"]:
            measure(src)
            analyze(src)
        else:
            analyze(src.removeprefix("summary-"))
