"""Fixed primary Gaia comparison and supplementary, control-calibrated diagnostics.
Use this only after the control ZIP files have been acquired.
"""

from epochplant import *

AO = 2018.0 + (334.0 + 0.515) / 365.0


def epoch(t):
    return 2015.0 + (np.asarray(t) / 21600.0 - 1717.6256) / 1461.0


def axial(x):
    return (x + 90.0) % 180.0 - 90.0


def peak(q):
    return (q.base + q.amp) * 0.5


def projected(q, angle):
    a = np.deg2rad(2.0 * angle)
    return q.c * np.cos(a) + q.s * np.sin(a)


def stats(x):
    return np.quantile(np.asarray(x), [0.01, 0.05, 0.16, 0.50, 0.84, 0.95, 0.99])


def ranks(q, source):
    stars = q[q.source_id != source]
    z = stars[~stars.source_id.isin(pd.read_csv(D / "matched.csv").source_id.iloc[:66])]
    target = q[q.source_id == source].iloc[0]
    out = []
    for group, g in [("all", stars), ("later", z)]:
        if len(g) == 0:
            continue
        for key, fn in [("primary", lambda s: s.amp), ("peak", peak)] + [
            (tag, lambda s, a=a: projected(s, a)) for tag, _, a, p in cases
        ]:
            y = fn(g)
            x = fn(target)
            count = (y >= x).sum()
            q1, q5, mid, p95, p99 = np.quantile(y, [0.01, 0.05, 0.5, 0.95, 0.99])
            out.append(
                dict(
                    set=group,
                    stat=key,
                    target=x,
                    n=len(y),
                    greater=count,
                    rank=(1 + count) / (1 + len(y)),
                    p01=q1,
                    p05=q5,
                    p50=mid,
                    p95=p95,
                    p99=p99,
                )
            )
    return pd.DataFrame(out)


def dist2(g, t):
    # Compare data with simulations, preserving c,s. Use coordinate-wise
    # medians and a winsorized covariance for measuring distances only.
    v = g[["c", "s"]].to_numpy()
    a = np.median(v, axis=0)
    u = v - a
    scale = 1.4826 * np.median(abs(u), axis=0)
    cov = np.cov(np.clip(u, -3.0 * scale, 3.0 * scale).T)
    Q = np.linalg.inv(cov)
    d = np.sqrt(np.sum((u @ Q) * u, axis=1))
    w = t[["c", "s"]].to_numpy(float) - a
    return d, np.sqrt(w @ Q @ w)


def checks(q, planted, src):
    target = q[q.source_id == src].iloc[0]
    out = []
    for (tag, method), p in planted.groupby(["case", "method"]):
        if tag == "control":
            pa = 8.0
            truth = 0.0
        else:
            pa = p.angle.iloc[0]
            truth = p.truth.iloc[0]
        u = p[p.source_id != src]
        v = projected(u, pa)
        x = projected(target, pa)
        d, h = dist2(u, target)
        rec = u.recovered if tag != "control" else u.sep5
        angle = abs(axial(u.pa - pa))
        cnt = (v <= x).sum()
        out.append(
            dict(
                case=tag,
                method=method,
                n=len(d),
                truth=truth,
                angle=pa,
                rec05=rec.quantile(0.05),
                rec=rec.median(),
                rec95=rec.quantile(0.95),
                within15=(angle < 15.0).mean(),
                da95=angle.quantile(0.95),
                targetPA=target.pa,
                off=axial(target.pa - pa),
                target=x,
                below=cnt,
                small=(1 + cnt) / (1 + len(d)),
                value01=v.quantile(0.01),
                value50=v.median(),
                d=h,
                far=(1 + (d >= h).sum()) / (1 + len(d)),
                c=u.c.median(),
                s=u.s.median(),
                base=u.base.median(),
                amp=u.amp.median(),
                peak=peak(u).median(),
            )
        )
    return pd.DataFrame(out)


def design(t, drift=False):
    a = np.deg2rad(2.0 * t.angle.to_numpy())
    X = np.column_stack([np.ones(len(t)), np.cos(a), np.sin(a)])
    if drift:
        X = np.column_stack([X, (epoch(t.sec) - AO)[:, None] * X])
    return X


def regress(v, drift=False, n=4096, seed=9531):
    """Resample entire groups of neighboring transits. No pixel independence."""
    X = design(v, drift)
    y = v.res.to_numpy()
    err = v.err.to_numpy()
    group, ids = pd.factorize(v.cluster)
    rng = np.random.default_rng(seed)
    a = rng.multinomial(len(ids), np.ones(len(ids)) / len(ids), size=n)
    a = np.vstack([np.ones(len(ids)), a])
    base = a[:, group] / err[None, :] ** 2
    z = base.copy()
    for _ in range(8):
        M = X.T @ (z[:, :, None] * X[None, :, :])
        rhs = (z * y) @ X
        good = np.linalg.cond(M) < 1.0e8
        M[~good] = np.eye(X.shape[1])
        q = np.linalg.solve(M, rhs[:, :, None])[:, :, 0]
        diff = q @ X.T - y
        z = base / np.sqrt(1.0 + (diff / (2.0 * err)) ** 2)
    if not good[0]:
        raise ValueError("The full sample is poorly conditioned")
    q = q[good]
    d = pd.DataFrame(
        q, columns=["base", "c", "s"] + (["db", "dc", "ds"] if drift else [])
    )
    d["amp"] = np.hypot(d.c, d.s)
    d["pa"] = np.degrees(0.5 * np.arctan2(d.s, d.c)) % 180.0
    d["dpa"] = axial(d.pa - d.pa.iloc[0])
    d["peak"] = peak(d)
    d["spread"] = np.sqrt(8.0 * d.amp)
    for k, sep, pa, f in cases:
        d[k] = projected(d, pa)
    if not drift:
        result = estimate(v)
        np.testing.assert_allclose(
            d.iloc[0, :3].to_numpy(),
            [result["base"], result["c"], result["s"]],
            atol=1.0e-7,
        )
    return d


def boot(v):
    out = []
    for name, e in [("static", False), ("drift", True)]:
        z = regress(v, e, 8192)
        for k in z.columns:
            if k == "pa":
                continue
            val = z[k].iloc[0]
            sub = z[k].iloc[1:]
            row = dict(model=name, n=len(sub), term=k, value=val)
            for label, x in zip(
                ["p025", "p16", "p50", "p84", "p975"],
                np.quantile(sub, [0.025, 0.16, 0.5, 0.84, 0.975]),
            ):
                row[label] = x
            out.append(row)
    return pd.DataFrame(out)


def split(v, r):
    a = []

    def compute(tag, t, **kw):
        if len(t) < 7 or t.cluster.nunique() < 4:
            return
        a.append(dict(tag=tag, **estimate(t, **kw)))

    compute("primary", v)
    compute("mean_fit", v, robust=False)
    compute("median", v, method="med")
    for test, key in [
        (epoch(v.sec) < 2017.5, "time"),
        (pd.factorize(v.cluster)[0] % 2 == 0, "groups"),
        (v.fov == 1, "telescope"),
    ]:
        for s, b in [("1", test), ("2", ~test)]:
            compute(key + s, v[b])
    for key, b in [("AF2-5", r.ccd <= 5), ("AF6-9", r.ccd > 5)]:
        compute(key, average(r[b], minccd=2))
    return a


def sensitivity(tag, source, reveal):
    names = controls() + (["target"] if reveal else [])
    meta, y = dataset(names)
    m = measure(meta, y)
    a = []
    for label, k, u, n, wide in [
        ("primary", "13", 0, 6, False),
        ("simple", "13", 1, 6, False),
        ("extended", "13", 2, 6, False),
        ("4controls", "13", 0, 4, False),
        ("12controls", "13", 0, 12, False),
        ("wide", "13", 0, 6, True),
    ] + [("harmonic" + k, k, 0, 6, False) for k in ["12", "14", "24", "25"]]:
        d = scans(m[selection(m, wide)])
        r = residuals(d, k, u, n, source)
        v = average(r)
        if label == "primary":
            v["year"] = epoch(v.sec)
            v.to_csv(D / (tag + "-used.csv"), index=False)
            a.extend(split(v, r))
            b = boot(v)
            b.to_csv(D / (tag + "-boot.csv"), index=False)
            print(
                b[b.term.isin(["amp", "dpa", "peak", "dc", "ds"])]
                .round(2)
                .to_string(index=False),
                flush=True,
            )
        elif len(v) >= 8:
            a.append(dict(tag=label, **estimate(v)))
    z = pd.DataFrame(a)
    z.to_csv(D / (tag + "-splits.csv"), index=False)
    print(
        z[["tag", "n", "clusters", "base", "c", "s", "amp", "pa", "ec", "es"]]
        .round(2)
        .to_string(index=False),
        flush=True,
    )


def compare(tag, lib, source):
    q = pd.read_csv(D / (tag + "-fit.csv"))
    z = pd.read_csv(D / (lib + "-fit.csv"))
    if source == TARGET:
        # Blinding check. Adding the target never modifies a reference.
        old = z.sort_values("source_id")
        new = q[q.source_id != TARGET].sort_values("source_id")
        assert (
            len(new) == len(old) == 218
            and (new.source_id.to_numpy() == old.source_id.to_numpy()).all()
        )
        for key in ["amp", "base", "c", "s"]:
            np.testing.assert_allclose(old[key], new[key], atol=1.0e-8, rtol=0.0)
    v = ranks(q, source)
    v.to_csv(D / (tag + "-ranks.csv"), index=False)
    print(v.round(4).to_string(index=False))
    p = pd.read_csv(D / ("planted-" + lib + ".csv"))
    u = checks(q, pd.concat([z.assign(case="control", method="uninjected"), p]), source)
    u.to_csv(D / (tag + "-recovery.csv"), index=False)
    print(
        u[
            [
                "case",
                "method",
                "n",
                "rec05",
                "rec",
                "rec95",
                "within15",
                "target",
                "value01",
                "value50",
                "small",
                "far",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


def run(tag="field", mode="survey"):
    if mode == "survey":
        q, _, _ = main(tag, False)
        assert len(q) == 218
        large(tag, 6)
    elif mode == "pilot":
        s = pd.read_csv(D / "matched.csv").source_id.iloc[0]
        compare(tag, tag, s)
        sensitivity(tag, s, False)
    elif mode == "reveal":
        assert len(pd.read_csv(D / (tag + "-fit.csv"))) == 218
        assert len(pd.read_csv(D / ("planted-" + tag + ".csv"))) == 218 * 6
        main("target13", True)
        compare("target13", tag, TARGET)
        sensitivity("target13", TARGET, True)


if __name__ == "__main__":
    run(*sys.argv[1:])
