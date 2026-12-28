"""Aligned quadrupole stress test for the six occultation assignments.
Gravity is truncated at quadrupoles. Relative orbit within that model
allows all accumulated precession and periodic changes in phase.
"""

import ctypes
from scipy.integrate import solve_ivp
from reconmc import *
from pathlib import Path
import numpy as np, pandas as pd, sys

D = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
library = ctypes.CDLL(str(root / "polar.so"))
model = library.model
model.argtypes = [ctypes.c_int, D, D, ctypes.c_double, D, D]
model.restype = ctypes.c_int


def position(t, x, Q):
    p = np.empty((len(t), 3))
    out = np.empty(4)
    if (
        model(
            len(t),
            np.require(t, dtype=float, requirements="C"),
            np.require(x, dtype=float, requirements="C"),
            Q,
            p,
            out,
        )
        != 0
    ):
        raise ValueError("invalid pericenter")
    return p, out


def start(z):
    x = columns(z)
    x[:, 0] = np.exp(x[:, 0])
    return x


def matrix(code):
    a = np.loadtxt(root / f"final5-{code}-inputs.txt", skiprows=1)
    return a[:, 0].copy(), a[:, 3:].reshape(-1, 2, 3).copy(), a[:, 1:3].copy()


def target(m, swap):
    return m * np.where((int(swap) & np.array([1, 2, 4, 0, 8, 16]))[:, None], -1.0, 1.0)


def predict(t, pr, x, Q):
    p, d = position(t, x, Q)
    return np.einsum("tji,ti->tj", pr, p), d


def verify():
    print("independent forward integration vs radial quadrature")
    test = []
    for a, e, P in [
        (2520.0, 0.012, 12.79),
        (1440.0, 0.743, 6.397),
        (1400.0, 0.875, 6.31),
    ]:
        for Q in (0.0, 30.0, 600.0, 2000.0):
            x = np.array([BASE / P, np.log(a), 0.0, 0.0, 0.0, e, 0.0])
            t = np.linspace(0.0, 38.0 * P / BASE, 256)
            p, detail = position(t, x, Q)
            mass, prec, pr, r3 = detail
            mu = mass * G * 1.0e18 * DAY**2
            rp = a * (1.0 - e)
            ra = a * (1.0 + e)
            # Equal specific energies at the radial turning points.
            h2 = (
                2.0
                * mu
                * ((1.0 / rp - 1.0 / ra) + 0.5 * Q * (rp ** (-3) - ra ** (-3)))
                / (1.0 / rp**2 - 1.0 / ra**2)
            )
            v = np.r_[rp, 0.0, 0.0, 0.0, 0.0, np.sqrt(h2) / rp]

            def force(t, y):
                rr = y[:3] @ y[:3]
                return np.r_[y[3:], -mu * (1.0 + 1.5 * Q / rr) * y[:3] * rr ** (-1.5)]

            u = solve_ivp(
                force,
                (0.0, t[-1] * BASE),
                v,
                rtol=6.0e-13,
                atol=2.0e-12,
                t_eval=t * BASE,
                method="DOP853",
            )
            err = np.max(abs(u.y[:3].T - p))
            test.append(
                dict(
                    a=a,
                    e=e,
                    Q=Q,
                    P=P,
                    radial=pr,
                    advance=prec * 180 / np.pi,
                    mass=mass,
                    max_km=err,
                )
            )
    c = pd.DataFrame(test)
    print(c.round(7).to_string(index=False), flush=True)
    assert c.max_km.max() < 0.002
    c.to_csv(root / "shape-test.csv", index=False)
    peak = 0.0
    for code in orders:
        d0 = pd.read_csv(root / f"final6-{code}-groups.csv")
        d0 = d0[(d0.circ == 0) & (d0.loss < 60.0)]
        t, pr, y = matrix(code)
        for x, r in zip(start(d0), d0.itertuples(index=False)):
            yhat, j = predict(t, pr, x, 0.0)
            err = np.sum((yhat - target(y, r.swap)) ** 2)
            peak = max(peak, abs(err - r.loss))
            assert abs(j[0] - r.mass) < 1.0e-6
    print("largest zero-Q loss difference", peak)
    assert peak < 2.0e-7


from functools import lru_cache


@lru_cache(maxsize=1)
def reserved():
    return prepare(pd.read_csv(root / "reserved-time.csv"))


def solve(z, init, Q):
    t, pr, y = z

    def cost(x):
        try:
            a, j = predict(t, pr, x, Q)
        except ValueError:
            return np.full(y.size, 1.0e5)
        return (a - y).ravel()

    f = least_squares(cost, init, method="lm", max_nfev=100, ftol=1.0e-10, xtol=5.0e-13)
    x = f.x
    try:
        p, o = predict(t, pr, x, Q)
    except ValueError:
        return x, dict(loss=1.0e12, admissible=False)
    a = np.exp(x[1])
    e = np.hypot(*x[5:])
    rp = a * (1.0 - e)
    mass, pre, period, r3 = o
    y0, x0 = reserved()
    prev, _ = predict(x0, y0, x, Q)
    return x, dict(
        loss=sum(f.fun**2),
        hst=sum(f.fun[:-2] ** 2),
        occ=sum(f.fun[-2:] ** 2),
        azimuth=650.0 / x[0],
        radial=period,
        advance=180.0 * pre / np.pi,
        turns=(t[0] - t[-1]) * 650.0 / period * pre / TAU,
        a=a,
        rp=rp,
        mass=mass,
        e=e,
        f=x[0],
        cosi=x[2],
        node=x[3],
        lam=x[4],
        h=x[5],
        k=x[6],
        east06=prev[1, 0],
        north06=prev[1, 1],
        east12=prev[2, 0],
        north12=prev[2, 1],
        admissible=(rp >= 170.0 and 1.12 <= mass <= 15.68 and x[0] > 0.0),
        nfev=f.nfev,
    )


def paths(keys, step=25.0, prefix="curve"):
    rows = []
    for code in keys:
        d = pd.read_csv(root / f"final6-{code}-groups.csv")
        r = d[d.circ == 0].sort_values("loss").head(1)
        ini = start(r)[0]
        swap = r.iloc[0].swap
        t, pr, y = matrix(code)
        z = t, pr, target(y, swap)
        last = ini
        for Q in np.arange(0.0, 2000.01, step):
            last, rec = solve(z, last, Q)
            rows.append(dict(code=code, swap=swap, Q=Q, **rec))
        sub = pd.DataFrame(rows)
        print(
            sub[
                (sub.code == code)
                & sub.Q.isin(
                    [0.0, 25.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 1500.0, 2000.0]
                )
            ][
                [
                    "code",
                    "Q",
                    "loss",
                    "advance",
                    "azimuth",
                    "e",
                    "mass",
                    "east12",
                    "north12",
                    "admissible",
                ]
            ]
            .round(5)
            .to_string(index=False),
            flush=True,
        )
    pd.DataFrame(rows).to_csv(root / (prefix + "-shape.csv"), index=False)


if __name__ == "__main__":
    if "check" in sys.argv:
        verify()
    if "paths" in sys.argv:
        paths(["T3", "T5", "T6", "M5", "M6", "P3"])
