"""Paired projections on native pixels for a locked set of candidate curves."""

from pathlib import Path
import numpy as np, pandas as pd, sys, time
from scipy.interpolate import CubicSpline
from scipy.special import gammaln
import longphot as lp

names = [
    "kick",
    "push",
    "square",
    "lag",
    "fast",
    "impulse",
    "forcing",
    "charge",
    "chargeplus",
    "timing",
]
pairs = [
    ("kick", "lag"),
    ("kick", "square"),
    ("push", "lag"),
    ("push", "square"),
    ("lag", "square"),
    ("lag", "fast"),
    ("lag", "forcing"),
    ("lag", "charge"),
    ("lag", "impulse"),
    ("lag", "timing"),
    ("impulse", "square"),
    ("fast", "square"),
    ("forcing", "square"),
    ("square", "charge"),
    ("square", "chargeplus"),
    ("charge", "chargeplus"),
]
indices = np.array([[names.index(x), names.index(y)] for x, y in pairs])
offsets = np.r_[0.0, -np.arange(34.0, 82.0, 4.0), np.arange(34.0, 82.0, 4.0)]


def summaries(t, u, v, data, F, grid, info, ofs, wide=1.0, axis=0.0, sky="plane"):
    scale = t.scale
    # Interpolate centers at each native pixel along the track, using the same width and brightness.
    order = ["beta", "sd", *names]
    k = CubicSpline(grid.x.to_numpy(), grid[order].to_numpy(), axis=0)(u)
    if not np.isfinite(k).all():
        raise ValueError((t.tag, u.min(), u.max()))
    beta, sig = k[:, :2].T
    shift = k[:, 2:] - k[:, 2:3]
    y = v - k[:, 2]
    x = (u - info.x) / (info.hi - info.lo)
    skycols = [np.ones(len(u)), x, y * 0.01]
    if sky == "quad":
        skycols.extend([x * x, x * y * 0.01, (y * 0.01) ** 2])
    Q = np.linalg.qr(np.column_stack(skycols), mode="reduced")[0]
    data = data - Q @ (Q.T @ data)
    h = wide * np.hypot(0.50 * F, sig)
    flux = 0.22 * np.minimum(beta / 0.006, 16.0) ** 0.27 * t.ap * scale**2 / u
    norm = flux / (np.sqrt(2.0 * np.pi) * h)
    width = min(t.hi, info.hi) - max(t.lo, info.lo)
    h0 = wide * np.hypot(0.50 * F, info.sd)
    m0 = (
        (0.22 * min(info.beta / 0.006, 16.0) ** 0.27 * t.ap * scale / info.x) ** 2
        * width
        / (2.0 * np.sqrt(np.pi) * h0)
    )
    # The artificial profile has Moffat wings. It is added after the pixel mask has been set.
    bp = min(5.0, max(2.2, t.beta))
    alpha = np.hypot(F, 2.355 * sig) / (2.0 * np.sqrt(2.0 ** (1.0 / bp) - 1.0))
    mag = flux * np.exp(gammaln(bp - 0.5) - gammaln(bp - 1.0)) / (np.sqrt(np.pi) * alpha)
    low = shift.min(1)
    high = shift.max(1)
    tol = 7.0 * h
    out = []
    for off in ofs:
        r = y - off - axis
        J = (r >= low - tol) & (r <= high + tol)
        if J.sum() < 15:
            continue
        dist = r[J, None] - shift[J]
        K = norm[J, None] * np.exp(-0.5 * (dist / h[J, None]) ** 2)
        D = K.T @ K
        m = np.diag(D)
        cross = Q[J].T @ K
        G = D - cross.T @ cross
        w = np.sqrt(np.maximum(np.diag(G), 1.0e-20))
        S = (data[J] @ K) / w
        rho = G[indices[:, 0], indices[:, 1]] / (w[indices[:, 0]] * w[indices[:, 1]])
        # Responses of the matched filters to one unit of each artificial profile.
        if off:
            P = mag[J, None] * (1.0 + (dist / alpha[J, None]) ** 2) ** (0.5 - bp)
            B = (K.T @ P - cross.T @ (Q[J].T @ P)) / w[:, None]
        else:
            B = np.zeros(G.shape)
        out.append((off, S, w, m / m0, rho, B))
    return out


def resolve(t, grid, rows, *, offs=offsets, case="base"):
    u, v, f, gap = lp.load(t)
    F = t.fwhm
    clip = dict(strict=3.6, loose=5.8).get(case, 4.8)
    floor = max(3.2, F * dict(strict=2.1, loose=1.15).get(case, 1.5))
    use = (
        (np.abs(f) < clip)
        & (gap > floor)
        & np.isfinite(f)
        & (u >= rows.lo.min())
        & (u <= rows.hi.max())
    )
    u, v, f = [q[use] for q in (u, v, f)]
    use = abs(v - np.interp(u, grid.x, grid.kick)) < 117.0
    u, v, f = [q[use] for q in (u, v, f)]
    for h in rows.itertuples():
        # Restrict to the intersection of detector coverage and the nominal segment.
        l = max(h.lo, t.lo)
        r = min(h.hi, t.hi)
        j = (u >= l) & (u < r)
        if j.sum() < 60 or r - l < 0.2 * (h.hi - h.lo):
            continue
        wide = dict(broad=1.40, thin=0.78).get(case, 1.0)
        axis = dict(up=0.18, down=-0.18).get(case, 0.0)
        block = summaries(t, u[j], v[j], f[j], F, grid, h, offs, wide=wide, axis=axis, sky=case)
        for off, *vals in block:
            meta = dict(row=h.Index, off=off, source=t.source, case=case)
            yield meta, vals


def build(src, allcases=True):
    d = pd.read_csv("paths" + src + ".csv")
    d = d[d.beta.between(0.012, 0.19, inclusive="left")]
    e = pd.read_csv("grid" + src + ".csv.gz").groupby("tag")
    rows = []
    items = []
    start = time.perf_counter()
    for j, t in enumerate(lp.select(src)):
        m = d[d.tag == t.tag]
        if not len(m):
            continue
        cases = ["base"]
        if allcases:
            cases += ["strict", "loose", "quad", "up", "down", "broad", "thin"]
        for case in cases:
            for meta, a in resolve(
                t, e.get_group(t.tag), m, offs=offsets if case == "base" else [0.0], case=case
            ):
                rows.append(meta)
                items.append(a)
        if j % 12 == 0:
            print(j, t.tag, len(rows), round(time.perf_counter() - start, 1), flush=True)
    x = pd.DataFrame(rows)
    target = x.off == 0.0
    c = x.case == "base"
    print(
        "segment counts",
        len(x),
        int((target & c).sum()),
        "elapsed",
        time.perf_counter() - start,
        flush=True,
    )
    x.to_csv("choice" + src + ".csv", index=False)
    np.savez_compressed(
        "choice" + src + ".npz",
        **{
            k: np.asarray(p, dtype=float)
            for k, p in zip(["s", "w", "cover", "rho", "b"], zip(*items))
        },
    )


if __name__ == "__main__":
    for name in sys.argv[1:]:
        build(name)
