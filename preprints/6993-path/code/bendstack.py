"""Visual check from native pixels. No choice of track when weighting sky-subtracted light."""

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, gaussian_filter1d


def build():
    import longphot as lp

    # Keep all native segments in the reference beta range, independent of transverse coverage of any one curve.
    d = pd.read_csv("pathsztf.csv")
    d = d[d.beta.between(0.012, 0.19, inclusive="left")]
    grid = pd.read_csv("gridztf.csv.gz").groupby("tag")
    models = ["kick", "square", "lag", "fast", "push"]
    x0, dx, nx = 0.30, 0.01, 440
    y0, dy, ny = -34.0, 0.20, 300
    signal = np.zeros((ny, nx))
    weight = signal.copy()
    curves = np.zeros((nx, len(models)))
    den = np.zeros(nx)
    n = 0
    for t in lp.select("ztf"):
        rows = d[d.tag == t.tag]
        if len(rows) == 0:
            continue
        g = grid.get_group(t.tag)
        u, v, f, gap = lp.load(t)
        use = (
            (abs(f) < 4.8)
            & (gap > max(3.2, 1.5 * t.fwhm))
            & (u >= rows.lo.min())
            & (u <= rows.hi.max())
        )
        u, v, f = [q[use] for q in (u, v, f)]
        use = abs(v - np.interp(u, g.x, g.kick)) < 117.0
        u, v, f = [q[use] for q in (u, v, f)]
        k = CubicSpline(g.x, g[["beta", "zero", *models]], axis=0)(u)
        for h in rows.itertuples():
            l = max(h.lo, t.lo)
            r = min(h.hi, t.hi)
            j = (u >= l) & (u < r)
            if j.sum() < 60 or r - l < 0.2 * (h.hi - h.lo):
                continue
            n += 1
            X, Y, F = u[j], v[j], f[j]
            beta, zero, kick = k[j, :3].T
            Q = np.linalg.qr(
                np.column_stack(
                    [np.ones(len(X)), (X - h.x) / (h.hi - h.lo), (Y - kick) * 0.01]
                ),
                mode="reduced",
            )[0]
            F = F - Q @ (Q.T @ F)
            # Weight by expected light integrated across the entire profile. Independent of transverse ordinate.
            w = 0.22 * np.minimum(beta / 0.006, 16.0) ** 0.27 * t.ap * t.scale**2 / X
            km = X * t.dist * 149597870.7 / 206264.806
            ix = np.floor((km * 1.0e-6 - x0) / dx).astype(int)
            iy = np.floor((Y - zero - y0) / dy).astype(int)
            valid = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
            iy, ix = iy[valid], ix[valid]
            w = w[valid]
            np.add.at(signal, (iy, ix), w * F[valid])
            np.add.at(weight, (iy, ix), w * w)
            np.add.at(
                curves, ix, (k[j, 2:][valid] - zero[valid, None]) * w[:, None] ** 2
            )
            np.add.at(den, ix, w * w)
    print("segments", n)
    data = dict(
        signal=signal,
        weight=weight,
        models=np.array(models),
        curves=curves,
        denom=den,
        x=x0 + (np.arange(nx) + 0.5) * dx,
        y=y0 + (np.arange(ny) + 0.5) * dy,
    )
    np.savez_compressed("bendstack.npz", **data)


def image(path="bendstack.npz", xs=0.113, ys=0.85):
    with np.load(path) as a:
        x = a["x"]
        y = a["y"]
        sx = xs / (x[1] - x[0])
        sy = ys / (y[1] - y[0])

        def filt(v, s):
            return gaussian_filter(v, (sy * s, sx * s), mode="constant")

        w = filt(a["weight"], 1 / np.sqrt(2.0)) / (4 * np.pi * sy * sx)
        view = filt(a["signal"], 1.0) / np.sqrt(np.maximum(w, 1.0e-16))
        den = gaussian_filter1d(a["denom"], sx, mode="constant")
        m = (
            gaussian_filter1d(a["curves"], sx, axis=0, mode="constant")
            / np.maximum(den, 1.0e-16)[:, None]
        )
        return x, y, view, dict(zip(a["models"], m.T))


if __name__ == "__main__":
    build()
