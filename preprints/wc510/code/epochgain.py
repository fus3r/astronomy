"""Calibrate how the finite 18-sample image changes the small-separation approximation.
This check probes interpolation and estimator behavior. It cannot certify the telescope.
"""

from epochplant import *


def theoretical(d, p, pitch):
    # Shift theorem for infinite windows. width=U log(|F1|/|F3|).
    phi = 2.0 * np.pi * d / (18.0 * pitch)
    q = p * (1.0 - p)
    U = 2.0 * (18.0 * pitch / (2.0 * np.pi)) ** 2 / 8
    return (
        0.5
        * U
        * (
            np.log1p(-4.0 * q * np.sin(0.5 * phi) ** 2)
            - np.log1p(-4.0 * q * np.sin(1.5 * phi) ** 2)
        )
        / (q * d * d)
    )


def test(whole=False):
    meta, y = dataset(controls() + ["target"])
    m = measure(meta, y)
    m["order"] = np.arange(len(m))
    a = scans(m[selection(m)])
    v = residuals(a, "13", 0, 6)
    if not whole:
        v = v[v.source_id == TARGET]
    y = y[v.order.to_numpy()]
    ref = average(v)[["source_id", "tid", "res"]]
    by = ref.source_id.eq(TARGET).to_numpy()
    print(len(v), len(ref), "target", by.sum(), flush=True)
    stats = []
    for delta in [2.0, 8.0, 16.0, 24.0, 32.0, 40.0, 48.0, 56.0, 64.0, 70.0]:
        for method in ("fourier", "spline"):
            for p in (0.2, 0.35, 0.5, 0.65, 0.8):
                dn = delta / v.pitch.to_numpy()
                z = np.pad(y, [(0, 0), (9, 9)], mode="edge")
                injected = p * shift(z, -dn * (1 - p), method) + (1.0 - p) * shift(
                    z, dn * p, method
                )
                w, se = freq(v, injected, 1, 3)
                t = average(v.assign(res=w - v.reference))
                assert np.array_equal(t.tid, ref.tid)
                gain = (t.res.to_numpy() - ref.res.to_numpy()) / (
                    delta**2 * p * (1.0 - p)
                )
                expected = theoretical(delta, p, v.pitch.mean())
                for sub, mask in [("target", by), ("controls", ~by)]:
                    if not mask.sum():
                        continue
                    g = gain[mask]
                    r = np.quantile(g, [0.001, 0.01, 0.5, 0.99, 0.999])
                    stats.append(
                        dict(
                            set=sub,
                            d=delta,
                            method=method,
                            p=p,
                            theory=expected,
                            n=len(g),
                            low=g.min(),
                            p001=r[0],
                            p01=r[1],
                            median=r[2],
                            p99=r[3],
                            p999=r[4],
                            high=g.max(),
                            outside=((g < 0.9) | (g > 1.15)).sum(),
                            far=((g < 0.8) | (g > 1.25)).sum(),
                        )
                    )
    q = pd.DataFrame(stats)
    q.to_csv(D / ("gain.csv" if whole else "gain-probe.csv"), index=False)
    print(
        q.groupby(["set", "d", "method"])
        .agg(
            low=("low", "min"),
            p001=("p001", "min"),
            mid=("median", "median"),
            p999=("p999", "max"),
            high=("high", "max"),
            outside=("outside", "sum"),
            far=("far", "sum"),
        )
        .round(4)
        .to_string()
    )


if __name__ == "__main__":
    test("all" in sys.argv)
