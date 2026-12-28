"""Tempered sequential Monte Carlo. Marginal likelihood gain over no event.
All assignment codes use the same positions and size prior.
"""

from reconfit import *
from scipy.special import ndtr, ndtri, logsumexp
from time import perf_counter


def prior(x, width=100.0, ellipse=False):
    a = ndtr(x)
    h = 7.2 + 0.3 * x[:, 6]
    low = ndtr((0.02 - 0.072) / 0.076)
    hi = ndtr((1.0 - 0.072) / 0.076)
    p = 0.072 + 0.076 * ndtri(
        np.minimum(np.nextafter(1.0, 0.0), low + (hi - low) * a[:, 7])
    )
    r = 664.5 * 10.0 ** (-h * 0.2) / np.sqrt(p)
    g = a[:, 8]
    y = np.column_stack(
        [
            C.ravel() + (a[:, :6] - 0.5) * (2.0 * width),
            r * np.sqrt(g),
            r * np.sqrt(1.0 - g),
            a[:, 9],
        ]
    )
    if ellipse:
        y = np.column_stack([y, 0.6 + 0.4 * a[:, 10:12], np.pi * a[:, 12:14]])
    return y, h, p, g


def particles(score, dims, n, steps, seed):
    assert n % 2 == 0
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, dims))
    ell = score(x)
    b, z, it, moves, tries = 0.0, 0.0, 0, 0, 0
    while b < 1.0:
        it += 1
        lo = b
        hi = 1.0
        for j in range(35):
            t = 1.0 if j == 0 else 0.5 * (lo + hi)
            w = np.exp((t - b) * (ell - ell.max()))
            if w.sum() ** 2 >= 0.70 * n * (w @ w):
                if t == 1.0:
                    break
                lo = t
            else:
                hi = t
        z += np.log(w.mean()) + (t - b) * ell.max()
        b = t
        k = np.searchsorted(np.cumsum(w), (np.arange(n) + rng.random()) * w.sum() / n)
        rng.shuffle(k)
        x = x[k]
        ell = ell[k]
        # Alternate half populations. Conditional on the fixed half, the difference
        # of two uniform independent rows is symmetric. Accept against the target density.
        n2 = n // 2
        for j in range(steps):
            for h in [0, n2]:
                d = slice(h, h + n2)
                q = x[n2 - h : n - h]
                u = x[d]
                mask = np.ones((n2, dims), bool)
                if j % 3 == 0:
                    mask = rng.random((n2, dims)) < (0.3 if j % 2 == 0 else 0.65)
                    mask[np.arange(n2), rng.integers(0, dims, n2)] = True
                s = (2.38 / np.sqrt(2.0 * mask.sum(axis=1))) * rng.uniform(
                    0.55, 1.15, n2
                )
                if j % 5 == 1:
                    s[:] = 1.0
                delta = (q[rng.integers(0, n2, n2)] - q[rng.integers(0, n2, n2)]) * s[
                    :, None
                ]
                y = u + (delta + rng.normal(0.0, 0.002, size=delta.shape)) * mask
                v = score(y)
                loga = b * (v - ell[d]) - 0.5 * np.sum((y - u) * (y + u), axis=1)
                ok = np.log(rng.random(n2)) < loga
                x[d][ok] = y[ok]
                ell[d][ok] = v[ok]
                moves += ok.sum()
                tries += n2
        assert it < 150 and np.isfinite(ell).all()
    return x, ell, dict(logz=z, nsteps=it, acceptance=moves / tries, peak=ell.max())


def fields(y, code):
    u = vectors(y, code)
    ratio = np.min(y[:, 6:8] ** 2, axis=1) / np.max(y[:, 6:8] ** 2, axis=1)
    return dict(
        e=u[:, 0],
        n=u[:, 1],
        sep=np.hypot(*u[:, :2].T),
        pa=np.degrees(np.arctan2(*u[:, :2].T)) % 180.0,
        eastStar=u[:, 2],
        northStar=u[:, 3],
        sepStar=np.hypot(*u[:, 2:].T),
        paStar=np.degrees(np.arctan2(*u[:, 2:].T)) % 180.0,
        d1=y[:, 6] * 2.0,
        d2=y[:, 7] * 2.0,
        fp=y[:, 8],
        fr=(1.0 - y[:, 8]) / y[:, 8],
        ratio=ratio,
    )


def run(key, n=4096, steps=12, reps=3):
    start = perf_counter()
    d = load()
    width = 100.0
    ellipse = key == "ellipse"
    weights = None
    if key == "wide":
        width = 150.0
    elif key == "track":
        d = load("track.csv.gz")
    elif key == "rms":
        # Estimate a per-station out-of-event scale independent of the selected assignment.
        q = d[(d.time < -340.0) | (d.time > -100.0)]
        scale = ((q.flux - 1.0) ** 2 / q.err**2).groupby(q.site).mean()
        print("RMS factors", scale**0.5)
        weights = 1.0 / (d.err.to_numpy() ** 2 * d.site.map(scale).to_numpy())
    elif key == "flat":
        q = d[(d.time < -340.0) | (d.time > -100.0)]
        weights = 1.0 / d.site.map(q.groupby("site").err.median()).to_numpy() ** 2
    elif key.startswith("no"):
        d = d[d.site != key[2:]]
    else:
        assert key in ("ellipse", "circle")
    l = Scores(d, weights)
    rows = []
    for i in range(reps):
        for j, code in enumerate(orders):
            seed = 921091 + i * 117 + j
            x, ell, r = particles(
                lambda x: l(prior(x, width, ellipse)[0], code),
                14 if ellipse else 10,
                n,
                steps,
                seed,
            )
            y, h, p, g = prior(x, width, ellipse)
            f = fields(y, code)
            # Same albedos and aspect, illustrative ratio likelihood common to all assignments.
            like = np.exp(-0.5 * ((f["ratio"] - 0.81) / 0.06) ** 2)
            r.update(
                model=code,
                rep=i,
                n=n,
                steps=steps,
                seed=seed,
                ratio_gain=np.log(like.mean()),
                ratio_eff=like.sum() ** 2 / (like @ like),
            )
            for name, v in {**f, "H": h, "albedo": p, "area": g}.items():
                r[name + "_lo"], r[name], r[name + "_hi"] = np.percentile(
                    v, [16.0, 50.0, 84.0]
                )
            np.savez(root / f"samples-{key}-{code}-{i}.npz", y=y, h=h, p=p, ell=ell)
            rows.append(r)
            q = pd.DataFrame(rows)
            q.to_csv(root / f"weights-{key}.csv", index=False)
            print(
                key,
                code,
                i,
                *(
                    round(r[c], 3)
                    for c in [
                        "logz",
                        "ratio_gain",
                        "peak",
                        "sep",
                        "pa",
                        "sepStar",
                        "paStar",
                        "d1",
                        "d2",
                        "fp",
                        "acceptance",
                    ]
                ),
                "elapsed",
                round(perf_counter() - start, 1),
                flush=True,
            )
    by = q.assign(same=q.logz + q.ratio_gain).groupby("model")
    print(by[["logz", "same"]].agg(["mean", "std"]).round(3).to_string())


if __name__ == "__main__":
    run(sys.argv[1], *map(int, sys.argv[2:]))
