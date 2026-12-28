"""Check both previously selected spin templates on forced WISE fluxes, before any thermal fit."""

import numpy as np, pandas as pd
from ellspin import record, inputs, unpack, ell
from rotation import phase


def profiles(q, grid):
    d = record(q.mjd.to_numpy() + 2400000.5, 0.0, 0.0, "r")
    pars = pd.read_csv("ellpre.csv")
    p = unpack(pars.iloc[0])
    pro = unpack(pars[pars.B > 0].iloc[0])
    args = inputs(d)[:3]
    ts = []
    for par in (p, pro):
        for u in grid:
            temp = par.copy()
            temp[1] += u
            ts.append(10 ** (-0.4 * ell(*args, temp)))
    return np.column_stack(ts), 10 ** (-0.4 * phase(d.alpha.to_numpy(), 0.15)) / (
        d.rh.to_numpy() * d.delta.to_numpy()
    ) ** 2


def gain(q, b, grid, offset=0.0, sky=False):
    t, m = profiles(q, grid)
    w = q.err.values**-2
    m = m / np.mean(m)
    y = q.flux.values - offset * q.err.values

    def per(j):
        sel = np.where(q.visit == j)[0]
        z = np.column_stack([np.ones(len(sel)), t[sel]]) * m[sel, None]
        score = np.sum((w * y)[sel, None] * z, axis=0)
        chi = (score if sky else score.clip(0.0)) ** 2 / np.sum(
            w[sel, None] * z * z, axis=0
        )
        return (chi[1:] - chi[0]).reshape(2, len(grid))

    a = np.stack([per(j) for j in np.unique(q.visit)])
    return a


def angle(z, g):
    j = np.argmax(z, axis=-1)
    return g[j]


def block(q, key, b, off, sky=False, draw=12000):
    g = np.arange(-120, 120) / 480.0
    idx = len(g) // 2
    a = gain(q, b, g, off, sky)
    r = a[:, 0, idx]
    p = a[:, 1, idx]
    rng = np.random.default_rng(20261227)
    n = len(a)
    wt = rng.multinomial(n, np.ones(n) / n, size=draw)
    best = angle(a.sum(0), g)
    diff = wt @ (r - p)
    gr = wt @ a[:, 0]
    da = (angle(gr, g) - best[0] + 0.25) % 0.5 - 0.25
    lo, hi = np.quantile(da, [0.025, 0.975]) + best[0]
    rand = a[np.arange(n), 0, rng.integers(len(g), size=(draw, n))].sum(1)
    rec = dict(
        b=b,
        sample=key,
        n=len(q),
        epochs=n,
        retro=r.sum(),
        pro=p.sum(),
        delta=r.sum() - p.sum(),
        dlo=np.quantile(diff, 0.025),
        dhi=np.quantile(diff, 0.975),
        rpos=int((r > 0).sum()),
        prefer=int((r > p).sum()),
        wrongR=a[:, 0, idx + 60].sum(),
        wrongP=a[:, 1, idx + 60].sum(),
        dr=best[0],
        dp=best[1],
        low=lo,
        high=hi,
        topR=a[:, 0].sum(0).max(),
        topP=a[:, 1].sum(0).max(),
        random_high=rand.max(),
        nabove=int((rand >= r.sum()).sum()),
        draw=draw,
    )
    return rec, a, g


def run():
    x = pd.read_csv("wiforced.csv", dtype={"name": str})
    ctrl = pd.read_csv("heatcontrol.csv")
    out = []
    profiles = []
    vis = []
    for b in [1, 2]:
        y = x[x.qual & (x.b == b)].copy()
        q = y[y.kind == "body"]
        off = ctrl.loc[(ctrl.b == b) & (ctrl.visit == -1), "offset"].iloc[0]
        for key, f in [
            ("all", q),
            ("2010", q[q.visit == 0]),
            ("2014-24", q[q.visit > 0]),
            ("good sky", q[(q.q == 10) & (q.near > 3.0)]),
            ("catalog", q[q.detected]),
            ("absent", q[~q.detected]),
            ("no offset", q),
        ]:
            r, a, g = block(f, key, b, off if key != "no offset" else 0.0)
            out.append(r)
            if key == "all":
                profiles.extend(
                    [
                        dict(b=b, shift=w, retro=v[0], pro=v[1])
                        for w, v in zip(g, a.sum(0).T)
                    ]
                )
                for i, visit in enumerate(np.unique(q.visit)):
                    c = a[i, :, len(g) // 2]
                    vis.append(
                        dict(
                            b=b,
                            visit=visit,
                            n=int((f.visit == visit).sum()),
                            retro=c[0],
                            pro=c[1],
                        )
                    )
        for nm, f in y[y.kind == "blank"].groupby("name"):
            r, _, _ = block(f, "blank " + nm, b, off, True)
            out.append(r)
    d = pd.DataFrame(out)
    d.to_csv("wiphase.csv", index=False)
    pd.DataFrame(vis).to_csv("wispinvis.csv", index=False)
    pd.DataFrame(profiles).to_csv("wishifts.csv", index=False)
    print(
        d[~d["sample"].str.startswith("blank")]
        .drop(columns=["draw", "wrongP", "dp", "topR"])
        .round(3)
        .to_string(index=False)
    )
    print(d[d["sample"].str.startswith("blank")].groupby("b").retro.agg(["min", "max"]))


if __name__ == "__main__":
    run()
