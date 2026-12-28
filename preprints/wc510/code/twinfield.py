"""Identify the moving target at the commanded position before fitting a profile."""

import numpy as np, pandas as pd, sys, warnings
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from twinorbit import base
from twinreplay import read as pull, cutout as location


def mad(a):
    return np.nanmedian(np.abs(a - np.nanmedian(a))) * 1.4826


def choose(which):
    d = pd.read_csv(base / "selection.csv")
    if which in ("first", "second", "all"):
        d = d[(d.role == "study") & ~d.broad]
        if which == "first":
            d = d[d["index"] <= 3]
        if which == "second":
            d = d[d["index"] > 3]
    elif which == "reveal":
        d = d[(d.role == "reserved") & ~d.broad]
    elif which == "wide":
        d = d[(d.role == "study") & d.broad]
    elif which == "end":
        d = d[(d.role == "reserved") & d.broad]
    else:
        d = d[d.role == which]
    assert len(d) and d.dataRights.eq("PUBLIC").all()
    return d


def align(ids, L=72):
    j, i = np.mgrid[-L : L + 1, -L : L + 1]
    rows = []
    pics = []
    for tag in ids:
        meta, z, q, r = pull(tag)
        pos = np.array((j + meta["y"], i + meta["x"]))

        def warp(a):
            return ndi.map_coordinates(
                a, pos, order=1, mode="constant", cval=0.0, prefilter=False
            )

        good = (q == 0) & np.isfinite(z)
        w = warp(good.astype(float))
        im = warp(np.where(good, z, 0.0)) / np.maximum(0.05, w)
        pics.append(np.where(w >= 0.65, im / meta["sd"], np.nan))
        rows.append(dict(obs_id=tag, **meta))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        stack = np.nanmedian(pics, axis=0)
        stack = np.where(np.isfinite(pics).sum(0) >= len(pics) // 2 + 1, stack, 0.0)
    return rows, np.array(pics), stack


def peaks(z, r=55, n=6):
    L = z.shape[0] // 2
    v = ndi.gaussian_filter(np.nan_to_num(z), 0.75)
    j, i = np.indices(z.shape)
    sky = np.hypot(j - L, i - L) > 20
    v /= mad(v[sky])
    at = (ndi.maximum_filter(v, size=5) == v) & (np.hypot(j - L, i - L) < r)
    y, x = np.where(at)
    k = np.argsort(-v[y, x])[:n]
    return np.array([x[k] - L, y[k] - L, v[y[k], x[k]]]).T


def patch(z, q, r, x, y, L=7):
    cx = round(x)
    cy = round(y)
    j, i = np.mgrid[-L : L + 1, -L : L + 1]
    sl = np.s_[cy - L : cy + L + 1, cx - L : cx + L + 1]
    return np.array([i, j, z[sl], r[sl], q[sl]]), cx, cy


H = 11
J, I = np.mgrid[-H : H + 1, -H : H + 1]
