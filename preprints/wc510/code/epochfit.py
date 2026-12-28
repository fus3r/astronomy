"""Cross-validated, differential line-width measurement in Gaia DR4 epoch images.
Widths are in mas^2. The reference set never includes the star being measured.
"""

from epochread import *


def selection(d, wide=False):
    good = (
        (d.gate == 0)
        & ((d["flags"] & 1023) == 0)
        & np.isfinite(d.w13)
        & (d.flux > 10000.0)
        & (d.center.between(4.0, 13.0))
    )
    if not wide:
        good &= abs(d.centroid) < 100.0
    return good


def catalog():
    m = pd.read_csv(D / "matched.csv")
    p = pd.read_csv(D / "gaia.csv")
    return pd.concat(
        [m, p[m.columns.intersection(p.columns)]], ignore_index=True
    ).set_index("source_id")


def scans(df):
    d = df.sort_values("sec").copy()
    d["sweep"] = (d.sec.diff() > 200.0).cumsum()
    assert d.groupby("sweep").sec.agg(lambda x: x.max() - x.min()).max() < 140.0
    assert d.groupby("sweep").fov.nunique().max() == 1
    d["cell"] = pd.factorize(pd.MultiIndex.from_frame(d[["sweep", "row", "ccd"]]))[0]
    return d.sort_values("cell").reset_index(drop=True)


def local(X, y, s, ac, ids, simple):
    # All rows are query positions, all columns are candidate reference stars.
    # A zero diagonal applies at every fit, including the outlier update.
    valid = (ids[:, None] != ids[None, :]) & (ids[None, :] != TARGET)
    if simple == 1:
        w = valid / (1.0 + ((ac[:, None] - ac[None, :]) / 350.0) ** 2)
    else:
        w = valid / (1.0 + ((ac[:, None] - ac[None, :]) / 850.0) ** 2)
    sigma = np.sqrt(30.0**2 + s * s)
    prior = np.diag(np.r_[0.0, np.ones(X.shape[1] - 1)])
    weights = w / sigma[None, :] ** 2
    for i in range(4):
        M = X.T @ (weights[:, :, None] * X[None, :, :]) + prior
        rhs = (weights * y[None, :]) @ X
        if not i and not np.all(valid.any(axis=1)):
            raise ValueError("No reference")
        p = np.linalg.solve(M, rhs[:, :, None])[:, :, 0]
        u = (y[None, :] - p @ X.T) / sigma[None, :]
        weights = (w / sigma[None, :] ** 2) / np.sqrt(1.0 + (u / 2.0) ** 2)
    pred = (X * p).sum(axis=1)
    var = (X * np.linalg.solve(M, X[:, :, None])[:, :, 0]).sum(axis=1)
    effective = weights.sum(axis=1) ** 2 / np.sum(weights * weights, axis=1)
    return pred, np.sqrt(np.maximum(0.0, var)), effective


def residuals(d, k="13", simple=0, limit=6, only=None):
    if only is not None:
        d = d[d.cell.isin(d.loc[d.source_id == only, "cell"])].copy()
    d = d.reset_index(drop=True)
    s = catalog().loc[d.source_id]
    ac = d.ac.to_numpy(float)
    c = (s.bp_rp.to_numpy() - 1.55) / 0.2
    mag = (s.phot_g_mean_mag.to_numpy() - 15.4) / 0.45
    u = (ac - 1000.0) / 1000.0
    p = d.phase.to_numpy() * 2.0 * np.pi
    t = d.center.to_numpy() - 8.5
    X = np.column_stack(
        [
            np.ones(len(d)),
            220.0 * u,
            85.0 * u * u,
            42.0 * c,
            18.0 * mag,
            35.0 * t,
            14.0 * t * t,
            16.0 * np.sin(p),
            16.0 * np.cos(p),
        ]
    )
    if simple == 1:
        X = X[:, :2]
    elif simple == 2:
        X = np.column_stack(
            [
                X,
                100.0 * u**3,
                50.0 * u * c,
                12.0 * np.sin(p * 2.0),
                12.0 * np.cos(2.0 * p),
            ]
        )
    y = d["w" + k].to_numpy()
    s = d["s" + k].to_numpy()
    ids = d.source_id.to_numpy()
    z = np.full((3, len(d)), np.nan)
    for indices in d.groupby("cell", sort=False).indices.values():
        it = ids[indices]
        eligible = it[it != TARGET]
        if len(set(eligible)) < limit or len(set(eligible)) <= 1:
            continue
        ix = indices if only is None else indices[it == only]
        if not len(ix):
            continue
        r = local(X[indices], y[indices], s[indices], ac[indices], it, simple)
        z[:, indices] = np.array(r)
    d["reference"], d["sref"], d["neff"] = z
    d["err"] = np.sqrt(s * s + d.sref**2 + 20.0**2)
    d["res"] = y - d.reference
    if only is not None:
        d = d[d.source_id == only]
    return d[d.res.notna()].copy()


def average(r, minccd=4):
    a = r.groupby(["source_id", "tid"])
    u = r.copy()
    u["z"] = u.res
    for i in range(3):
        d = (u.res - u.groupby("tid").z.transform("median")) / u.err
        w = 1.0 / (u.err**2 * np.sqrt(1.0 + (d / 1.8) ** 2))
        u["z"] = (u.res * w).groupby(u.tid).transform("sum") / w.groupby(
            u.tid
        ).transform("sum")
        if i > 0:
            break
    u["w"] = w
    t = (
        u.groupby(["source_id", "tid"])
        .agg(
            n=("res", "size"),
            res=("z", "first"),
            w=("w", "sum"),
            med=("res", "median"),
            ref=("reference", "median"),
            neff=("neff", "median"),
            sec=("sec", "first"),
            angle=("theta", "median"),
            fov=("fov", "first"),
            row=("row", "first"),
            ac=("ac", "first"),
        )
        .reset_index()
    )
    t["err"] = np.sqrt(1.0 / t.w + 12.0**2)
    t = t[t.n >= minccd].sort_values(["source_id", "sec"]).reset_index(drop=True)
    t["cluster"] = (t.sec.diff().abs() > 86400.0).cumsum()
    return t


def estimate(v, method="res", robust=True):
    theta = np.deg2rad(2.0 * v.angle.to_numpy())
    X = np.column_stack([np.ones(len(v)), np.cos(theta), np.sin(theta)])
    y = v[method].to_numpy()
    err = v.err.to_numpy()
    w = 1.0 / err**2
    for i in range(8 if robust else 1):
        m = np.linalg.inv(X.T @ (w[:, None] * X))
        z = m @ (X.T @ (w * y))
        r = y - X @ z
        if robust:
            w = 1.0 / (err**2 * np.sqrt(1.0 + (r / (2.0 * err)) ** 2))
    wr = X * (w * r)[:, None]
    v1 = np.zeros((v.cluster.nunique(), 3))
    np.add.at(v1, pd.factorize(v.cluster)[0], wr)
    cov = m @ v1.T @ v1 @ m
    a, b, p = z
    mag = np.hypot(b, p)
    errg = np.sqrt(np.maximum(np.diag(cov), 0.0))
    return dict(
        n=len(v),
        clusters=v.cluster.nunique(),
        base=a,
        c=b,
        s=p,
        amp=mag,
        pa=np.degrees(0.5 * np.arctan2(p, b)) % 180.0,
        sep5=np.sqrt(8.0 * mag),
        ea=errg[0],
        ec=errg[1],
        es=errg[2],
        cov=cov[1, 2],
        med=np.median(np.abs(r)),
        rms=np.std(r),
        cond=np.linalg.cond(m),
    )


def main(
    label, reveal=False, k="13", simple=0, limit=6, wide=False, only=None, write=True
):
    names = controls() + (["target"] if reveal else [])
    meta, y = dataset(names)
    m = measure(meta, y)
    d = scans(m[selection(m, wide)])
    r = residuals(d, k, simple, limit, only)
    t = average(r)
    rows = []
    for src, v in t.groupby("source_id"):
        if len(v) < 8 or v.cluster.nunique() < 4:
            continue
        rows.append(dict(source_id=src, **estimate(v)))
    q = pd.DataFrame(rows)
    if write:
        q.to_csv(D / (label + "-fit.csv"), index=False)
        t.to_csv(D / (label + "-transits.csv"), index=False)
    print(label, len(m), len(d), len(r), len(t), len(q), flush=True)
    if only is None:
        print(
            q[q.source_id != TARGET][
                [
                    "n",
                    "base",
                    "c",
                    "s",
                    "amp",
                    "pa",
                    "sep5",
                    "ec",
                    "es",
                    "med",
                    "rms",
                    "cond",
                ]
            ]
            .quantile([0.0, 0.1, 0.5, 0.9, 0.99, 1.0])
            .round(2)
            .to_string()
        )
    if reveal:
        print(q[q.source_id == TARGET].round(3).to_string(index=False), flush=True)
    return q, t, r


if __name__ == "__main__":
    main(sys.argv[1], "reveal" in sys.argv, limit=int(sys.argv[2]))
