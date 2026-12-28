"""Post hoc check against two-path mixtures with free nonnegative light per segment."""
from pathlib import Path
from fractions import Fraction
import argparse
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
# Column order follows code/arcmeasure.py. Retain K, Q, L, F and the refit K'.
TRACKS = [0, 2, 3, 4, 5]
PAIRS = [0, 1, 4, 5, 11, 8, 10]


def collect(src):
    m = pd.read_csv(src / "choiceztf.csv")
    d = pd.read_csv(src / "pathsztf.csv").iloc[m.row]
    good = d.beta.between(0.012, 0.112, inclusive="left").to_numpy()
    with np.load(src / "choiceztf.npz") as z:
        return dict(
            row=m.row.to_numpy()[good], night=d.night.to_numpy(dtype="U10")[good],
            off=m.off.to_numpy()[good], mode=m["case"].to_numpy(dtype="U8")[good],
            S=z["s"][good][:, TRACKS], W=z["w"][good, 3],
            cover=z["cover"][good][:, TRACKS], rho=z["rho"][good][:, PAIRS],
            inj=z["b"][good][:, TRACKS][:, :, TRACKS],
        )


def weights(a, b, h):
    # Project L onto the nonnegative span of T,Q, including either boundary ray.
    if np.max(abs(h)) >= 1:
        raise ValueError("Degenerate template pair")
    u = (a - h*b) / (1 - h*h)
    v = (b - h*a) / (1 - h*h)
    both = (u > 0) & (v > 0)
    x = np.where(both, u, np.where(a >= b, a.clip(0), 0.))
    y = np.where(both, v, np.where(b > a, b.clip(0), 0.))
    # Outward perturbation creates room for rounding even when h is negative.
    delta = (np.maximum(np.maximum(a-x-h*y, b-h*x-y), 0.) + 2e-10) / (1+h)
    return np.ceil((x+delta)*1e10).astype(np.int64), np.ceil((y+delta)*1e10).astype(np.int64)


def certify(a, b, h, X, Y, W, S, floor):
    # Exact on the archived binary64 inner products and decimal coefficients.
    D, V = Fraction(0), Fraction(0)
    for ai, bi, hi, xi, yi, wi, si in zip(a, b, h, X, Y, W, S, strict=True):
        r, s, t = map(Fraction.from_float, (float(ai), float(bi), float(hi)))
        x, y = Fraction(int(xi), 10**10), Fraction(int(yi), 10**10)
        if max(abs(r), abs(s), abs(t)) >= 1 or 1+2*r*s*t-r*r-s*s-t*t <= 0:
            raise ValueError("Nonpositive Gram matrix")
        if min(x, y) < 0 or r > x+t*y or s > y+t*x:
            raise ValueError("Segment residual points into null family")
        w = Fraction(float(wi))
        l, u, q = (Fraction(float(val)) for val in si)
        D += w*(l-x*u-y*q)
        V += w*w*(1+x*x+y*y+2*t*x*y-2*r*x-2*s*y)
    if D <= 0 or V <= 0 or D*D <= Fraction(floor)**2*V:
        raise ValueError("Nominal lower bound failed")


def summarize(z, label, j, ah, floor):
    a, b, h = z["rho"][:, [ah, 2, ah+1]].T
    use = (z["cover"][:, [j, 1, 2]].min(axis=1) > .30)
    mode, off, dates = z["mode"], z["off"], z["night"]
    base = use & (mode == "base")
    take = base & (off == 0)
    X, Y = weights(a[use], b[use], h[use])
    x, y = np.zeros(len(a)), np.zeros(len(a))
    x[use], y[use] = X/1e10, Y/1e10
    k = take[use]
    W, S, B = z["W"], z["S"], z["inj"]
    certify(a[take], b[take], h[take], X[k], Y[k], W[take], S[take][:, [2, j, 1]], floor)
    d = W*(S[:, 2]-x*S[:, j]-y*S[:, 1])
    v = W**2*(1+x*x+y*y+2*h*x*y-2*a*x-2*b*y)
    if np.any(v[use] <= 0):
        raise ValueError("Invalid norm")

    def ratio(which, inject=None):
        value = d[which]
        if inject is not None:
            add = B[which, :, inject]
            value = value + .4*W[which]*(add[:, 2]-x[which]*add[:, j]-y[which]*add[:, 1])
        return value.sum()/np.sqrt(v[which].sum())

    days, ind = np.unique(dates[take], return_inverse=True)
    daily = np.stack([np.bincount(ind, weights=f[take]) for f in [d, v]], axis=1)
    omitted = daily.sum(axis=0) - daily
    leave = omitted[:, 0]/np.sqrt(omitted[:, 1])
    n = len(days)
    r = np.random.default_rng(20261228).multinomial(n, np.ones(n)/n, size=8000) @ daily
    lo, hi = np.percentile(r[:, 0]/np.sqrt(r[:, 1]), [2.5, 97.5])
    shifts = [base & (off == o) for o in np.unique(off) if o != 0]
    alt = [ratio(use & (off == 0) & (mode == m)) for m in np.unique(mode) if m != "base"]
    return dict(pair=label, segments=int(take.sum()), dates=n, positive=int((daily[:,0]>0).sum()),
                numerator=d[take].sum(), squared_norm=v[take].sum(), score=ratio(take),
                lo=lo, hi=hi, drop_min=leave.min(), drop_max=leave.max(),
                alternate_min=min(alt), alternate_max=max(alt),
                blank_max=max(map(ratio, shifts)),
                add_T_max=max(ratio(s, j) for s in shifts),
                add_Q_max=max(ratio(s, 1) for s in shifts))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, help="directory with the image replay")
    p.add_argument("--export", action="store_true", help="write the reference tables")
    args = p.parse_args()
    archive = DATA/"mixtures.npz"
    if args.export:
        np.savez_compressed(archive, **collect(args.source))
    with np.load(archive) as data:
        z = dict(data)
    if args.source and not args.export:
        for name, a in collect(args.source).items():
            if a.dtype.kind == "f":
                np.testing.assert_allclose(z[name], a, atol=2e-6, rtol=2e-6)
            else:
                np.testing.assert_array_equal(z[name], a)
    results = pd.DataFrame([summarize(z, *args0) for args0 in
                            [("K+Q", 0, 0, "5.77"), ("refit+Q", 4, 5, "2.93"), ("F+Q", 3, 3, "1.10")]])
    ref = DATA / "mixtures.csv"
    if args.export:
        results.to_csv(ref, index=False)
    pd.testing.assert_frame_equal(pd.read_csv(ref), results, rtol=1e-10, atol=1e-10)
    print(results.round(4).to_string(index=False))
