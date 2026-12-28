"""Plant artificial doubles on selected comparison stars only.
Every reference keeps its original pixels. Use the same selection and estimator.
"""

from epochfit import *
from scipy.ndimage import spline_filter1d

cases = [
    ("short", 16.25, 8.0, 0.60),
    ("long", 38.0, 73.0, 0.54),
    ("cross", 34.8, 100.0, 0.55),
]


def shift(v, t, method):
    if method == "spline":
        # Cubic B-spline, mirror boundary conditions outside the padded window.
        s = spline_filter1d(v, order=3, axis=1, mode="mirror")
        m = np.floor(-t).astype(int)
        r = (-t - m)[:, None]
        assert m.min() >= -1 and m.max() <= 0
        u = np.arange(18)[None, :] + m[:, None] + 9
        return (
            sum(
                np.take_along_axis(s, u + i, axis=1) * w
                for i, w in zip(
                    [-1, 0, 1, 2],
                    [
                        (1 - r) ** 3,
                        4 - 6 * r * r + 3 * r**3,
                        1 + 3 * r + 3 * r * r - 3 * r**3,
                        r**3,
                    ],
                )
            )
            / 6.0
        )
    if method == "fourier":
        return np.fft.irfft(
            np.fft.rfft(v)
            * np.exp(-2j * np.pi * np.fft.rfftfreq(v.shape[1])[None, :] * t[:, None]),
            n=v.shape[1],
        )[:, 9:-9]
    raise ValueError(method)


def synthetic(d, y, sep, pa, p, method):
    dn = sep * np.cos(np.deg2rad(d.theta.to_numpy() - pa)) / d.pitch.to_numpy()
    a = y.astype(float)
    v = np.pad(a, [(0, 0), (9, 9)], mode="edge")
    return p * shift(v, -dn * (1 - p), method) + (1.0 - p) * shift(v, dn * p, method)


def trial(d, y, method, src, tag, sep, pa, p, k="13", limit=3):
    ii = d.source_id.to_numpy() == src
    u = d.loc[ii]
    a = synthetic(u, y[ii], sep, pa, p, method)
    m = d.copy()
    upd = measure(u, a)
    m.loc[ii, upd.columns] = upd
    r = residuals(m[selection(m)], k, 0, limit, src)
    v = average(r)
    if len(v) < 8:
        return dict()
    return dict(
        source_id=src,
        case=tag,
        truth=sep,
        angle=pa,
        fraction=p,
        method=method,
        **estimate(v),
    )


def full(limit=3, n=6):
    meta, y = dataset(controls())
    d = measure(meta, y)
    d["order"] = np.arange(len(d))
    d = scans(d)
    y = y[d.order.to_numpy()]
    out = []
    for src in pd.read_csv(D / "matched.csv").source_id.iloc[:n]:
        if src not in set(d.source_id):
            continue
        for method in ["fourier", "spline"]:
            for z in cases:
                ans = trial(d, y, method, src, *z, limit=limit)
                if ans:
                    out.append(ans)
    q = pd.DataFrame(out)
    q["dpa"] = (q.pa - q.angle + 90.0) % 180.0 - 90.0
    q["recovered"] = np.sqrt(2.0 * q.amp / (q.fraction * (1.0 - q.fraction)))
    q.to_csv(D / f"planted-{n}.csv", index=False)
    print(
        q.groupby(["case", "method"])[["amp", "recovered", "dpa"]]
        .agg(["min", "median", "max"])
        .round(2)
        .to_string()
    )


def large(label="large", limit=6, k="13"):
    # For efficient repetitions retain each measured reference width, error and
    # quality cut, and change only the Fourier-ratio measurement of the query.
    meta, y = dataset(controls())
    d = measure(meta, y)
    d["order"] = np.arange(len(d))
    d = scans(d[selection(d)])
    u = residuals(d, k, 0, limit)
    y = y[u.order.to_numpy()]
    tabs = []
    for method in ["fourier", "spline"]:
        for tag, sep, ang, p in cases:
            a = synthetic(u, y, sep, ang, p, method)
            w, sw = freq(u, a, int(k[0]), int(k[1]))
            t = average(u.assign(res=w - u.reference))
            out = []
            for src, v in t.groupby("source_id"):
                if len(v) < 8 or v.cluster.nunique() < 4:
                    continue
                out.append(
                    dict(
                        source_id=src,
                        case=tag,
                        truth=sep,
                        angle=ang,
                        fraction=p,
                        method=method,
                        **estimate(v),
                    )
                )
            tabs.extend(out)
    q = pd.DataFrame(tabs)
    q["dpa"] = (q.pa - q.angle + 90.0) % 180.0 - 90.0
    q["recovered"] = np.sqrt(2.0 * q.amp / (q.fraction * (1.0 - q.fraction)))
    q.to_csv(D / f"planted-{label}.csv", index=False)
    print(
        q.groupby(["case", "method"])[["amp", "recovered", "dpa"]]
        .quantile([0.05, 0.50, 0.95])
        .round(2)
        .to_string()
    )


if __name__ == "__main__":
    if sys.argv[1] == "small":
        full(int(sys.argv[2]), int(sys.argv[3]))
    else:
        large(sys.argv[1], int(sys.argv[2]))
