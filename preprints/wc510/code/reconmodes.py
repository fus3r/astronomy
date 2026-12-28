"""Relative mass near the stationary points found by the discrete search.
Integration is local. No claim that every possible solution was found.
"""

from reconmc import *
from copy import copy
from pathlib import Path
import warnings


def matrices():
    v = pd.read_csv(base / "full4-time.csv")
    s = v[
        (v["part"] == "main") & v.visit.isin(["if8h04", "ifm601", "ifm603", "ifm604"])
    ]
    z = s.pivot(index="visit", columns="variant", values="ratio").sort_index()
    m = -2.5 * np.log10(z)
    a = v[v.part.str.len() == 9].merge(
        pd.read_csv(base / "selection.csv")[["obs_id", "role", "broad"]],
        how="left",
        left_on="part",
        right_on="obs_id",
    )
    a = a[a.visit.isin(z.index) & (a.role == "study") & (a.broad == False)]
    # Per-visit fit is the primary estimator. Frame-to-frame and variant spread
    # are diagnostics. No assumption of equal albedo is needed here.
    ad = -2.5 * np.log10(a.ratio)
    b = ad.groupby(a.visit).agg(["size", "min", "mean", "max", "std"])
    b["sem"] = b["std"] / np.sqrt(b["size"])
    b["contrast"] = m.sun
    b["vmin"] = m.min(axis=1)
    b["vmax"] = m.max(axis=1)
    b.to_csv(root / "contrasts.csv")
    return m.sun.to_numpy()


def penalty(delta, bit):
    # Integrated over a common, unknown signed contrast with flat measure.
    # The shared effective uncertainty combines measurement and physical changes.
    x = delta * np.where(int(bit) & np.array([1, 2, 4, 0]), -1.0, 1.0)
    diff = ((x - x.mean()) ** 2).sum() - ((delta - delta.mean()) ** 2).sum()
    return 0.5 * diff


def charts(code, d, cutoff):
    z = pd.read_csv(root / f"final6-{code}-groups.csv")
    z = z[(z.circ == 0) & (z.loss <= cutoff)].sort_values("loss")
    given = Joint(d, code)
    lst = []
    for j in range(len(z)):
        p = copy(given)
        p.family(z.iloc[[j]])
        p.index = j
        p.n0 = np.exp(p.cen[0])
        lst.append(p)
    for p in lst:
        p.others = [
            q
            for q in lst
            if p is not q and p.mask == q.mask and abs(p.n0 - q.n0) < 0.23
        ]
    return lst


def own(p, x):
    # Fixed disjoint charts separated by reference Student density, with angles
    # confined to one turn around each chart center in the two torus variables.
    pivot = p.origin.logpdf(x)
    ok = np.all(np.abs(x[:, 3:5] - p.cen[3:5]) <= np.pi, axis=1)
    for q in p.others:
        y = x.copy()
        y[:, 3:5] = q.cen[3:5] + (y[:, 3:5] - q.cen[3:5] + np.pi) % TAU - np.pi
        higher = q.origin.logpdf(y) > pivot
        ok &= (~higher) | (np.abs(np.exp(y[:, 0]) - q.n0) >= 0.115)
    return ok


def sample(p, n, seed):
    alt = None
    for j in range(2):
        x, y, h, ell, sq, lw = p.draw(min(8192, n), seed + 270 + j, alt)
        if len(x) < 20:
            break
        center, cov = moments(x, np.minimum(lw, np.quantile(lw, 0.997)))
        alt = Density(center, cov + 0.05 * p.cov, 1.08)
    x, y, h, ell, sq, lw = p.draw(n, seed, alt)
    m = own(p, x)
    return [v[m] for v in (x, y, h, ell, sq, lw)]


def around(angle, origin, period):
    return origin + (angle - origin + 0.5 * period) % period - 0.5 * period


def params(p, x, y, h, sq, ell):
    f, a, e, _, P, Q = cart(x)
    mass = (TAU * f / (BASE * DAY)) ** 2 * a**3 / G / 1.0e18
    vol = (y[:, 6] ** 3 + y[:, 7] ** 3) * (4.0 * np.pi / 3.0)
    u = fields(y, p.code)
    north = 0.0 if p.code in ["T5", "T3"] else 90.0
    stats = dict(
        period=BASE / f,
        a=a,
        ecc=e,
        mass=mass,
        density=mass * 1.0e6 / vol,
        rp=a * (1.0 - e),
        occ=u["sep"],
        ast=sq,
        flux=ell,
        d1=u["d1"],
        d2=u["d2"],
        fp=u["fp"],
        sepStar=u["sepStar"],
        paStar=around(u["paStar"], north, 180.0),
        H=h,
        albedo=664.5**2 * 10.0 ** (-0.4 * h) / (y[:, 6] ** 2 + y[:, 7] ** 2),
        paBody=around(u["pa"], 90.0, 180.0),
    )
    future = evaluate(x, *p.future)
    check = evaluate(p.cen[None, :], *p.future)
    for j, k in enumerate(["02", "06", "12"]):
        E, N = future[:, j].T
        a0 = np.degrees(np.arctan2(*check[0, j])) % 360.0
        stats["sep" + k] = np.hypot(E, N)
        stats["pa" + k] = around(np.degrees(np.arctan2(E, N)), a0, 360.0)
        stats["east" + k] = E
        stats["north" + k] = N
    return stats


def compute(prefix, scale, rep, cutoff, keys):
    d = pd.read_csv(base / "final5-visits.csv")
    delta = matrices()
    tabs = []
    summ = []
    for code in keys:
        ch = charts(code, d, cutoff)
        for p in ch:
            j = p.index
            n = scale * (8 if j == 0 else 2 if p.cost < 10.0 else 1)
            seed = 154321 + 100000 * list(orders).index(code) + 1000 * j + rep * 10
            x, y, h, ell, sq, lw = sample(p, n, seed)
            if len(x) < 10:
                raise ValueError((code, j, len(x)))
            f, a, e, _, _, _ = cart(x)
            mass = (TAU * f / (BASE * DAY)) ** 2 * a**3 / G / 1.0e18
            rates = {
                "thermal": np.zeros_like(e),
                "uniform": -np.log(2.0 * e),
                "cold": -0.5 * (e / 0.10) ** 2 - np.log(0.02),
            }
            if j == 0:
                stats = params(p, x, y, h, sq, ell)
                pad = root / (prefix + "-posterior")
                pad.mkdir(exist_ok=True)
                np.savez(
                    pad / (code + "-" + str(rep) + ".npz"),
                    x=x,
                    y=y,
                    h=h,
                    ell=ell,
                    sq=sq,
                    lw=lw,
                )
            for name, logr in rates.items():
                logs = lw + logr
                w = np.exp(logs - logsumexp(logs))
                if j == 0:
                    summ.append(
                        dict(model=code, rep=rep, prior=name, **report(stats, w))
                    )
                r = dict(
                    model=code,
                    rep=rep,
                    rank=j,
                    swap=p.mask,
                    cut=p.cost,
                    n=n,
                    kept=len(w),
                    seed=seed,
                    mean_period=w @ (BASE / f),
                    mean_e=w @ e,
                    mean_mass=w @ mass,
                    prior=name,
                    logw=logsumexp(logs) - np.log(n),
                    ess=ess(w),
                    maxweight=w.max(),
                    delta=penalty(delta, p.mask),
                )
                tabs.append(r)
            if j == 0 or tabs[-3]["ess"] < 30:
                print(
                    code,
                    j,
                    p.mask,
                    round(p.cost, 3),
                    n,
                    round(tabs[-3]["logw"], 3),
                    round(tabs[-3]["ess"], 2),
                    flush=True,
                )
        print(code, "charts", len(ch), flush=True)
    pd.DataFrame(tabs).to_csv(root / f"{prefix}-mass-{rep}.csv", index=False)
    pd.DataFrame(summ).to_csv(root / f"{prefix}-stats-{rep}.csv", index=False)


if __name__ == "__main__":
    prefix, n, cutoff, reps = sys.argv[1:5]
    for i in range(int(reps)):
        compute(prefix, int(n), i, float(cutoff), sys.argv[5:] or list(orders))
