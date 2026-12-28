"""Observer ephemerides at the published epoch and at Mohave Valley.
The station difference is an independent check on the sign of the star positions.
"""

from reconplane import *
from twineph import parse


def lookup(label, dt, site=None):
    f = root / ("ephem-" + label + ".txt")
    vals = parse(f)
    q = pd.DataFrame(vals, columns="jd ra dec dra ddec vmag rh delta sun v nu".split())
    assert len(q) == len(dt) and np.max(np.abs((q.jd - T0.jd) * 86400.0 - dt)) < 0.002
    q["dt"] = np.asarray(dt)
    return q


def tangent(q):
    return np.column_stack([(q.ra - RA) * COS, q.dec - DEC]) * 3600000.0


def geo():
    return lookup(
        "geo", [-690, -510, -320, -240, -180, -100, -50, 0, 50, 100, 200, 330]
    )


def track():
    d = pd.read_csv(root / "track.csv.gz")
    a = geo()
    p = np.polynomial.Polynomial.fit
    dt = a.dt.to_numpy()
    qp = [p(dt, v, 2).convert() for v in tangent(a).T]
    print(
        "JPL position and rates in J2000",
        [(float(q(0.0)), float(q.deriv()(0.0) * K)) for q in qp],
    )
    print(
        "position residual (km)",
        np.max(np.abs(np.array([q(dt) for q in qp]).T - tangent(a))) * K,
    )
    e = occultation().iloc[0]
    speed = np.array([e.dra, e.ddec]) * e.kmmas / 3.6
    for i, c in enumerate("xy"):
        d[c] += speed[i] * d.time - (qp[i](d.time) - qp[i](0.0)) * K
        d["v" + c] += speed[i] - qp[i].deriv()(d.time) * K
    d["exposure"] = np.where(d.site == "V-07", 1.83, d.exposure)
    d.to_csv(root / "projected.csv.gz", index=False)
    return d


def mohave(d):
    q = (
        d.loc[(d.site == "2-09") & (d.time > -250) & (d.time < -175)]
        .copy()
        .sort_values("time")
    )
    topo = lookup("mohave", q.time.to_numpy(), "2-09")
    z0 = tangent(geo().query("dt==0"))
    v = (z0 - tangent(topo)) * K
    xy = q[["x", "y"]].to_numpy()
    print("max deviation from JPL station plane (km)", np.max(abs(v - xy), axis=0))
    q[["topo_e", "topo_n"]] = tangent(topo)
    q[["xp", "yp"]] = v
    f = overlap(q, A, 90.5)
    g = overlap(q, A - B, 90.5)
    print(
        q[["time", "flux", "err", "x", "y", "xp", "yp", "topo_e", "topo_n"]]
        .assign(first=f, second=g)
        .round(3)
        .to_string(index=False)
    )
    q.to_csv(root / "mohave.csv", index=False)


if __name__ == "__main__":
    mohave(track())
