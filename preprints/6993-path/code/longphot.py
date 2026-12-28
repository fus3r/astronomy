"""Calibrate separated tiles in a common tangent plane without using the tail for registration."""

from pathlib import Path
import numpy as np, pandas as pd, sys
from scipy.interpolate import RectBivariateSpline
from scipy.spatial import cKDTree
from functools import lru_cache
from astropy.wcs import WCS
from astropy.io import fits
from native import tangent, mad
from caught import cent
from prebeam import orient
from ztfphot import colors, starpsf, source
from types import SimpleNamespace
from astropy import log

log.setLevel("ERROR")
here = Path("longwork")
here.mkdir(exist_ok=True)


def directions(ra, dec):
    a, d = np.deg2rad([ra, dec])
    return np.array(
        [
            [np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)],
            [-np.sin(a), np.cos(a), 0.0],
            [-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)],
        ]
    )


def invert(w, r0, d0, E, N):
    # Sky directions from tangent coordinates in radians.
    x, y, z = directions(r0, d0)
    v = (
        x[:, None]
        + (y[:, None] * E.reshape(-1) + z[:, None] * N.reshape(-1)) / 206264.806
    )
    ra = np.rad2deg(np.arctan2(v[1], v[0])) % 360.0
    dec = np.rad2deg(np.arctan2(v[2], np.hypot(v[0], v[1])))
    xx, yy = w.all_world2pix(ra, dec, 0)
    return np.stack([yy.reshape(E.shape), xx.reshape(E.shape)])


def coreframes(name):
    assert name == "ztf"
    return pd.concat(
        [pd.read_csv("ztf/work" + s + ".csv") for s in ["early", "reserved", "late"]],
        ignore_index=True,
    )


def frames(name):
    d = coreframes(name)
    f = pd.read_csv("ztf/long.csv")
    q = d.set_index("tag")
    for t in f.itertuples():
        if t.core not in q.index:
            continue
        row = q.loc[t.core].to_dict()
        path = Path("ztf/long") / (t.tag + ".fits")
        row.update(core=t.core, tag=t.tag, lo=t.lo, hi=t.hi, path=path, block=name)
        yield SimpleNamespace(**row)


@lru_cache(maxsize=3)
def refs(name, night):
    ds = []
    for kind in ["gaia", "ps"]:
        files = sorted(Path("ztf/longsky").glob(night + "_*" + kind + ".csv"))
        q = (
            pd.concat(
                [pd.read_csv(p, dtype={"id": str}) for p in files], ignore_index=True
            )
            .drop_duplicates("id")
            .reset_index(drop=True)
        )
        ds.append(q)
    return ds


def starfield(t, w, a, scale, F):
    gaia, ps = refs(t.block, t.night)
    g = tangent(gaia.RA_ICRS.to_numpy(), gaia.DE_ICRS.to_numpy(), t.ra, t.dec)
    g += gaia[["pmRA", "pmDE"]].fillna(0.0).to_numpy() * (t.jd - 2457389.0) / 365250.0
    u = tangent(ps.RAJ2000.to_numpy(), ps.DEJ2000.to_numpy(), t.ra, t.dec)
    G = gaia.Gmag.to_numpy()
    mag = ps[["rmag", "imag", "gmag", "zmag"]].min(axis=1).fillna(23.0).to_numpy()
    psv = np.stack([ps.rmag, ps.imag, ps.gmag], axis=-1)
    dd, ii = cKDTree(u).query(g)
    psv = psv[ii]
    psv[dd > 2.0] = np.nan
    sep = cKDTree(g).query(g, k=2)[0][:, 1]
    ys, xs = invert(w, t.ra, t.dec, *g.T)
    H, W = a.shape
    valid = (
        (xs >= 16)
        & (ys >= 16)
        & (xs < W - 16)
        & (ys < H - 16)
        & (G > 12.4)
        & (G < 20.1)
        & (sep > max(7.0, 2.05 * F))
        & (np.linalg.norm(g, axis=1) > 18.0)
    )
    measured = []
    for j in np.argsort(G[valid]):
        idx = np.flatnonzero(valid)[j]
        x, y = xs[idx], ys[idx]
        xc, yc, h = cent(a, x, y, max(1.25, F / scale))
        if not (h > 9.0 and np.hypot(xc - x, yc - y) * scale < 2.4):
            continue
        if not np.isfinite(
            a[round(yc) - 2 : round(yc) + 3, round(xc) - 2 : round(xc) + 3]
        ).all():
            continue
        measured.append((xc, yc, h, idx, G[idx], *psv[idx], sep[idx]))
        if len(measured) >= 220:
            break
    if len(measured) < 5:
        raise ValueError("few stars")
    v = np.array(measured)
    E = tangent(*w.all_pix2world(v[:, 0], v[:, 1], 0), t.ra, t.dec)
    dx = g[v[:, 3].astype(int)] - E
    pivot = np.median(E, axis=0)
    M = np.column_stack([np.ones(len(v)), E - pivot])
    keep = np.ones(len(v), bool)
    B = np.zeros((3, 2))
    for _ in range(4):
        if keep.sum() < 5:
            raise ValueError("too few matches")
        B[0] = np.median(dx[keep], axis=0)
        if (
            keep.sum() >= 12
            and np.linalg.cond(M[keep] / np.array([1.0, 200.0, 200.0])) < 60.0
        ):
            b = np.linalg.lstsq(M[keep], dx[keep], rcond=None)[0]
            if np.linalg.norm(b[1:, :]) < 0.003:
                B = b
        res = dx - M @ B
        norm = np.linalg.norm(res, axis=1)
        keep = norm < max(0.2, 2.8 * np.median(norm))
    rms = np.median(norm)
    rad = np.linalg.norm((E - pivot) @ B[1:, :], axis=1)
    if keep.sum() < 5 or rms > 0.46 or np.max(rad) > 1.3:
        raise ValueError("poor astrometry")
    # WCS interpolation is done on coordinates. The image intensity remains at detector centers.
    rx = np.linspace(0, W - 1, max(11, int(np.ceil(W / 72.0))))
    ry = np.linspace(0, H - 1, max(11, int(np.ceil(H / 72.0))))
    xx, yy = np.meshgrid(rx, ry)
    coarse = tangent(*w.all_pix2world(xx.ravel(), yy.ravel(), 0), t.ra, t.dec)
    coarse += B[0] + (coarse - pivot) @ B[1:, :]
    e, n = [
        RectBivariateSpline(ry, rx, k.reshape(len(ry), len(rx)))(
            np.arange(H), np.arange(W)
        )
        for k in coarse.T
    ]
    delta = E + M @ B - g[v[:, 3].astype(int)]
    du, dv = orient(*delta.T, t.pa)
    xi, yi = orient(*E.T, t.pa)
    meta = dict(
        nstar=keep.sum(),
        rms=rms,
        e1=B[0, 0],
        n1=B[0, 1],
        shear=np.linalg.norm(B[1:, :]),
        outerr=mad(dv[keep]),
        u0=xi[keep].min(),
        u1=xi[keep].max(),
    )
    return e, n, [(g, G), (u, mag)], v[keep], meta


def star_gap(t, w, e, n, masks, scale):
    H, W = e.shape
    gap = np.full((H, W), 100.0, dtype="f4")
    for pos, m in masks:
        k = m < 21.7
        yy, xx = invert(w, t.ra, t.dec, *pos[k].T)
        factor = 1.0 + 0.042 * np.maximum(0.0, 19.5 - m[k]) ** 2
        r = np.ceil(15.0 * factor / scale).astype(int) + 4
        sel = (xx > -r) & (xx < W + r) & (yy > -r) & (yy < H + r)
        for (ex, ey), xp, yp, f, c in zip(
            pos[k][sel], xx[sel], yy[sel], factor[sel], r[sel]
        ):
            ix, iy = round(xp), round(yp)
            sl = np.s_[
                max(0, iy - c) : min(H, iy + c + 1), max(0, ix - c) : min(W, ix + c + 1)
            ]
            gap[sl] = np.minimum(gap[sl], np.hypot(e[sl] - ex, n[sl] - ey) / f)
    return gap


def reduce(t):
    file = here / (t.tag + ".npz")
    if file.exists():
        with np.load(file) as h:
            return {k: h[k].item() for k in h.files if k not in ("u", "v", "a", "gap")}
    raw, head = fits.getdata(t.path, header=True)
    w = WCS(head)
    a = raw.astype(float)
    a[(a <= 0.0) | (a > 0.9 * head.get("SATURATE", 62000.0))] = np.nan
    sky = np.nanmedian(a)
    noise = mad(a)
    if not noise > 0:
        raise ValueError("no background")
    a = (a - sky) / noise
    scale = 3600.0 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
    ztf = t.survey == "ztf"
    F = head.get("SEEING", np.nan) * scale if ztf else t.fwhm
    if not (0.85 < F < 8.0):
        F = t.fwhm
    e, n, masks, st, meta = starfield(t, w, a, scale, F)
    gap = star_gap(t, w, e, n, masks, scale)
    # Convert core counts to the local noise scale before the stellar calibration.
    ap = t.ap * t.noise / noise
    size = t.fwhm
    beta = t.beta
    zp = 0.0
    dz = 0.0
    zpnum = 0
    if ztf:
        fit, refs = starpsf(a, e, n, scale, F, st)
        _, size, beta = fit
        col = colors(t, refs, head, noise)
        zp = col["zpc"]
        dz = zp - t.zpc
        zpnum = col["nzp"]
        ap *= 10.0 ** (0.4 * dz)
        if not (1.0 < size < 5.8 and abs(dz) < 1.9):
            raise ValueError("photometry")
    u, v = orient(e, n, t.pa)
    # Keep the outer pixels and off-axis strips only.
    keep = (u >= t.lo) & (u < t.hi) & (abs(v) < 275.0) & np.isfinite(a)
    if keep.sum() < 1200:
        raise ValueError("little coverage")
    meta.update(
        ap=ap,
        noise=noise,
        sky=sky,
        scale=scale,
        fwhm=size,
        beta=beta,
        zp=zp,
        dz=dz,
        zpnum=zpnum,
    )
    np.savez_compressed(
        file,
        u=u[keep].astype("f4"),
        v=v[keep].astype("f4"),
        a=a[keep].astype("f4"),
        gap=gap[keep],
        **meta,
    )
    return meta


def calibrate(name):
    rows = []
    for t in frames(name):
        old = dict(
            core=t.core,
            tag=t.tag,
            night=t.night,
            usable=t.usable,
            lo=t.lo,
            hi=t.hi,
            source=t.source,
            orgap=t.ap,
            orgwidth=t.fwhm,
        )
        if not t.path.exists():
            rows.append(dict(**old, result="no image"))
            continue
        if not t.usable:
            rows.append(dict(**old, result="core"))
            continue
        try:
            meta = reduce(t)
        except ValueError as ex:
            print("rejected", t.tag, str(ex), flush=True)
            rows.append(dict(**old, result=str(ex)))
            continue
        rows.append(dict(**old, result="ok", **meta))
        if len(rows) % 10 == 0:
            print(t.tag, flush=True)
    a = pd.DataFrame(rows)
    a.to_csv("tiles" + name + ".csv", index=False)
    x = a[a.result == "ok"]
    print(
        name,
        len(a),
        "accepted",
        len(x),
        x.core.nunique(),
        x.night.nunique(),
        flush=True,
    )
    print(a.result.value_counts(), flush=True)
    print(
        x.groupby("source")[["fwhm", "nstar", "rms", "outerr", "dz", "shear"]]
        .median()
        .round(5),
        flush=True,
    )


def load(t):
    with np.load(here / (t.tag + ".npz")) as z:
        return tuple(z[k].astype(float) for k in ["u", "v", "a", "gap"])


def select(name):
    d = pd.read_csv("tiles" + name + ".csv")
    lookup = {x.tag: x for x in frames(name)}
    for row in d[d.result == "ok"].itertuples():
        t = lookup[row.tag]
        t.ap = row.ap
        t.scale = row.scale
        t.fwhm = row.fwhm
        t.beta = row.beta
        yield t


if __name__ == "__main__":
    for name in sys.argv[1:]:
        calibrate(name)
