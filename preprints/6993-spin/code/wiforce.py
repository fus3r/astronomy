"""Detection-independent PSF photometry on individual WISE frames, with simultaneous fits of catalogued field objects."""

import warnings
import numpy as np, pandas as pd
from functools import lru_cache
from scipy.optimize import least_squares
from wicut import path, root, WCS, fits


def mad(x):
    x = np.asarray(x)
    return np.nanmedian(abs(x - np.nanmedian(x))) * 1.4826


@lru_cache(None)
def catalog(v):
    return pd.read_csv(root / f"stars{v}.csv", dtype={"ccf": str})


def load(t, b):
    a, h = fits.getdata(path(t, b), header=True)
    w = WCS(h)
    x, y = w.all_world2pix([[t.ra_u, t.dec_u]], 0)[0]
    d = catalog(t.visit)
    sel = (abs(d.DEJ2000 - t.dec_u) < 0.05) & (
        abs(d.RAJ2000 - t.ra_u) * np.cos(np.radians(t.dec_u)) < 0.055
    )
    d = d[sel].copy()
    ra = d.RAJ2000.to_numpy()
    de = d.DEJ2000.to_numpy()
    # Use only high-significance AllWISE motions, where available.
    dt = (t.mjd - 55400.0) / 365.25
    for col, v in [("pmRA", ra), ("pmDE", de)]:
        mu = d[col].to_numpy()
        mask = (abs(mu) > 5 * d["e_" + col].to_numpy()) & (abs(mu) < 2000)
        adj = mu[mask] * dt / 3.6e6
        if col == "pmRA":
            adj = adj / np.cos(np.deg2rad(t.dec_u))
        v[mask] += adj
    d["x"], d["y"] = w.all_world2pix(ra, de, 0)
    d["mag"] = d[f"W{b}mag"]
    d["det"] = d[f"e_W{b}mag"].notna()
    d["rank"] = d.W1mag if b == 1 else np.where(d.det, d.mag, d.W1mag + 0.2)
    d["r"] = np.hypot(d.x - x, d.y - y)
    d = d[(d.x > -4) & (d.y > -4) & (d.x < a.shape[1] + 4) & (d.y < a.shape[0] + 4)]
    return a.astype(float), h["MAGZP"], x, y, d


def grid(a, x, y, R=8):
    j, i = np.mgrid[-R : R + 1, -R : R + 1]
    u = i + int(round(x))
    v = j + int(round(y))
    ok = (u >= 0) & (u < a.shape[1]) & (v >= 0) & (v < a.shape[0])
    z = np.where(ok, a[v % a.shape[0], u % a.shape[1]], np.nan)
    return u - x, v - y, z


def kernel(p, x, y):
    ax, ay, rho, beta, dx, dy = p[:6]
    u = (x - dx) / ax
    v = (y - dy) / ay
    return (
        (beta - 1)
        * np.sqrt(1.0 - rho**2)
        / (np.pi * ax * ay)
        * (1.0 + u * u + v * v - 2 * rho * u * v) ** -beta
    )


def references(frames):
    for t, (a, zp, x, y, d) in frames:
        for s in d[
            (d.r > 8.0)
            & (d.ex == 0)
            & d.det
            & d.mag.between(9.0, 13.4)
            & d.x.between(7, a.shape[1] - 8)
            & d.y.between(7, a.shape[0] - 8)
        ].itertuples():
            dist = np.hypot(s.x - d.x, s.y - d.y)
            near = d[(dist > 0.2) & (dist < 5) & (d["rank"] < s.mag + 3.0)]
            if len(near):
                continue
            u, v, f = grid(a, s.x, s.y, 6)
            if not np.all(np.isfinite(f[np.hypot(u, v) < 1.9])):
                continue
            yield s.AllWISE, t.tag, s.mag, u, v, f, 10 ** ((zp - s.mag) * 0.4)


def train(frames, b):
    stars = list(references(frames))
    print("training", b, "star images", len(stars), len(set(k[0] for k in stars)))
    ps = []
    for name, tag, m, u, v, f, amp in stars:
        ok = np.isfinite(f) & (np.hypot(u, v) < 5)
        sky = np.nanmedian(f)
        noise = mad(f[np.hypot(u, v) > 4])

        def fun(p):
            model = p[6] * amp * kernel(p, u[ok], v[ok])
            return (model + p[7] - f[ok]) / np.hypot(noise, 0.032 * model)

        start = np.array([1.62, 1.62, 0.0, 2.05, 0.0, 0.0, 1.0, sky])
        res = least_squares(
            fun,
            start,
            bounds=(
                [0.9, 0.9, -0.35, 1.3, -1, -1, 0.35, sky - 6 * noise],
                [4.5, 4.5, 0.35, 6.0, 1, 1, 2.4, sky + 6 * noise],
            ),
            loss="soft_l1",
            max_nfev=24,
        )
        ps.append((m, res.cost / ok.sum(), *res.x[:7]))
    p = np.array(ps)
    good = (p[:, 1] < 1.5) & (p[:, 0] < 12.4)
    if good.sum() < 4:
        good = p[:, 1] < 1.5
    print("selected", good.sum())
    start = np.median(p[good, 2:8], axis=0)
    # Refine one shared profile by averaging across central subpixel locations on real stars.
    sa = [a for a, m in zip(stars, good) if m]
    if len(sa) > 200:
        sa = sa[:: int(np.ceil(len(sa) / 200))]
    u, v, f = [np.stack([r[i] for r in sa]) for i in [3, 4, 5]]
    n = np.array([max(0.1, mad(g[-2:, :])) for g in f])[:, None, None]
    ok = np.isfinite(f) & (np.hypot(u, v) < 5)
    z = np.nan_to_num(f)
    rate = np.array([t[6] for t in sa])[:, None, None]

    def fun(p):
        g = kernel(p, u, v)
        w = ok / np.hypot(n, 0.05 * rate * g) ** 2
        mu = np.sum(g * w, axis=(1, 2), keepdims=True) / np.sum(
            w, axis=(1, 2), keepdims=True
        )
        c = g - mu
        amp = np.sum(c * z * w, axis=(1, 2), keepdims=True) / np.sum(
            c * c * w, axis=(1, 2), keepdims=True
        )
        r = z - amp * g
        r -= np.sum(r * w, axis=(1, 2), keepdims=True) / np.sum(
            w, axis=(1, 2), keepdims=True
        )
        return (r * np.sqrt(w))[ok]

    res = least_squares(
        fun,
        start,
        bounds=([0.9, 0.9, -0.35, 1.3, -1, -1], [4.5, 4.5, 0.35, 6.0, 1.0, 1.0]),
        loss="soft_l1",
        max_nfev=30,
    )
    print("psf start", start.round(4), "joint", res.x.round(5))
    return res.x


def fit(a, p, x, y, d):
    u, v, z = grid(a, x, y)
    rad = np.hypot(u, v)
    ok = np.isfinite(z) & (rad < 7.6)
    g = kernel(p, u, v)
    frac = np.sum(g[ok] ** 2) / np.sum(g**2)
    if ok.sum() < 65 or frac < 0.70:
        return {}
    sky = mad(z[ok & (rad > 4.5)])
    if not np.isfinite(sky) or sky <= 0:
        return {}
    sel = d[(np.hypot(d.x - x, d.y - y) < 9) & (d["rank"] < 17.3)].copy()
    sel["dist"] = np.hypot(sel.x - x, sel.y - y)
    near = sel.dist.min() if len(sel) else 99.0
    risk = np.sum(
        10 ** (-0.4 * (sel["rank"] - 15.0)) * np.exp(-0.5 * (sel.dist / 1.7) ** 2)
    )
    m = [g, np.ones_like(u), u / 7.0, v / 7.0]
    for s in sel.itertuples():
        m.append(kernel(p, u + x - s.x, v + y - s.y))
    A = np.column_stack([h[ok] for h in m])
    r = z[ok]
    sd = np.ones(len(r)) * sky
    for _ in range(4):
        w = 1 / sd**2
        M = A.T @ (A * w[:, None])
        C = np.linalg.pinv(M, hermitian=True, rcond=1.0e-9)
        c = C @ (A.T @ (r * w))
        resid = r - A @ c
        bg = A[:, 4:] @ c[4:]
        sd = np.sqrt(sky**2 + (0.055 * bg) ** 2 + (0.025 * c[0] * A[:, 0]) ** 2)
        sd *= np.sqrt(np.maximum(1.0, np.abs(resid) / (3.0 * sd)))
    sig = np.sqrt(max(0, C[0, 0]))
    infl = sig / (sky / np.sqrt(np.sum(A[:, 0] ** 2)))
    core = rad[ok] < 3.2
    return dict(
        dn=c[0],
        sig=sig,
        frac=frac,
        inflate=infl,
        noise=sky,
        near=near,
        risk=risk,
        chi=np.median(abs(resid[core])) / sky,
        nstar=len(sel),
    )


def collect(nums, b):
    for j in nums:
        f = root / f"epoch{j}.csv"
        if not (root / f"stars{j}.csv").exists() or not f.exists():
            continue
        q = pd.read_csv(f, dtype={"scan_id": str, "tag": str})
        for t in q.itertuples():
            if path(t, b).exists():
                yield t, load(t, b)


def measure(frames, b, p):
    out = []
    for t, (a, zp, x, y, d) in frames:
        row = dict(
            tag=t.tag,
            b=b,
            visit=t.visit,
            mjd=t.mjd,
            q=t.qual_frame,
            detected=t.dist < 1.0,
            zp=zp,
        )
        out.append(
            dict(row, kind="body", name="6993", mag=np.nan, **fit(a, p, x, y, d))
        )
        fields = pd.concat(
            [d, pd.DataFrame([{"x": x, "y": y, "rank": 14.0, "AllWISE": "6993"}])],
            ignore_index=True,
        )
        for j, ang in enumerate(np.arange(6) * np.pi / 3.0):
            out.append(
                dict(
                    row,
                    kind="blank",
                    name=str(j),
                    mag=np.nan,
                    **fit(a, p, x + 14 * np.cos(ang), y + 14 * np.sin(ang), fields),
                )
            )
        for s in d[
            (d.r > 7.0)
            & d.det
            & d.mag.between(9.0, 15.4)
            & (d.ex == 0)
            & d.x.between(7, a.shape[1] - 8)
            & d.y.between(7, a.shape[0] - 8)
        ].itertuples():
            out.append(
                dict(
                    row,
                    kind="star",
                    name=s.AllWISE,
                    mag=s.mag,
                    **fit(a, p, s.x, s.y, fields[fields.AllWISE != s.AllWISE]),
                )
            )
    r = pd.DataFrame(out)
    r["flux"] = r.dn * 10 ** (-0.4 * r.zp)
    r["err"] = r.sig * 10 ** (-0.4 * r.zp)
    r["qual"] = (
        (r.q > 0)
        & (r.frac > 0.85)
        & (r.inflate < 1.6)
        & (r.inflate > 0.75)
        & (r.risk < 0.6)
        & (r.chi < 1.8)
        & (r.near > 1.75)
    )
    r["ratio"] = r.flux * 10 ** (0.4 * r.mag)
    r["sn"] = r.dn / r.sig
    return r


def analyze(nums, target="wi"):
    result = []
    for b in [1, 2]:
        frames = list(collect(nums, b))
        print("frames", b, len(frames))
        p = train(frames, b)
        d = measure(frames, b, p)
        result.append(d)
        with open(target + str(b) + "profile.txt", "w") as f:
            np.savetxt(f, p)
        z = d[d.qual]
        r = z[z.kind == "star"]
        print("stars", len(r))
        print(
            r.groupby(pd.cut(r.mag, [9, 12.4, 13.4, 14.4, 15.4]), observed=True)
            .ratio.agg(["size", "median", mad])
            .round(3)
        )
        print(z.groupby("kind").sn.agg(["size", "median", mad]).round(3))
        print(
            z[z.kind == "body"]
            .groupby("visit")
            .sn.agg(["size", "median", mad])
            .round(3)
        )
    out = pd.concat(result, ignore_index=True)
    out.to_csv(target + "forced.csv", index=False)


if __name__ == "__main__":
    analyze(range(18))
