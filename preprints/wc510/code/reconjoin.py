"""First Gaussian approximation to the occultation likelihood, numerical orbit search."""

from reconsmc import *
from twinfive import geom, base, projection, orient, unique, forecast
import subprocess


def samples(code, key="circle"):
    return np.vstack(
        [np.load(p)["y"] for p in sorted(root.glob(f"samples-{key}-{code}-*.npz"))]
    )


def field(name, code, key="circle", d=None):
    if d is None:
        d = pd.read_csv(base / (name + "-visits.csv"))
    z = np.loadtxt(base / (name + "-inputs.txt"), skiprows=1)
    if not np.allclose(z[:, 1:3] * d.sigma.to_numpy()[:, None], d[["e", "n"]]):
        raise ValueError("incompatible weights")
    y = samples(code, key)
    u = vectors(y, code)[:, :2]
    cen = u.mean(axis=0)
    cov = np.cov(u.T)
    h = occultation()
    p = projection(h)[0]
    w = np.linalg.inv(np.linalg.cholesky(cov))
    last = np.r_[(h.tdb.iloc[0] - 60983.456) / 650.0, w @ cen, (w @ p).ravel()]
    path = root / (name + "-" + code + "-inputs.txt")
    np.savetxt(path, np.vstack([z, last]), fmt="%.16g", comments="", header="6")
    return path, cen, cov


def work(src, name, code, start, d, folder="gaussian"):
    path, cen, cov = field(src, code, d=d)
    out = root / (name + "-" + code + "-fits.csv")
    subprocess.run([root / "six", path, start, out], check=True)
    q = geom(pd.read_csv(out))
    err = (calculate(q, d) - orient(q, d)) / d.sigma.to_numpy()[None, :, None]
    p = calculate(q, occultation())[:, 0]
    q["hst"] = (err**2).sum(axis=(1, 2))
    q["eocc"], q["nocc"] = p.T
    q["soc"] = np.hypot(*p.T)
    q["aoc"] = np.degrees(np.arctan2(*p.T)) % 360.0
    dx = p - np.where((q.swap.to_numpy() & 16) > 0, -1.0, 1.0)[:, None] * cen
    q["occ"] = np.sum((dx @ np.linalg.inv(cov)) * dx, axis=1)
    assert np.max(np.abs(q.hst + q.occ - q.loss)) < 2.0e-6
    keep = (q.rp >= 170.0) & (q.mass >= 1.12) & (q.mass <= 15.68)
    f = forecast(unique(q[keep]))
    f.to_csv(root / (name + "-" + code + "-groups.csv"), index=False)
    m = f.copy()
    m["model"] = code
    m["labels"] = m.swap % 8
    m["rev"] = m.swap // 16
    m["range"] = pd.cut(m.period, [0.0, 8.0, 11.0, 14.0, 21.0, 1.0e4], labels=False)
    g = m.drop_duplicates(["labels", "rev", "circ", "range"])
    print(code, cen.round(3), cov.round(3), flush=True)
    cols = [
        "model",
        "swap",
        "circ",
        "loss",
        "hst",
        "occ",
        "period",
        "ecc",
        "mass",
        "i18",
        "soc",
        "aoc",
    ]
    print(
        pd.concat([g.iloc[:2], g[(g.labels == 0)].iloc[:4]])
        .drop_duplicates()[cols]
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    return g


def search(src="primary5", name="joint6"):
    q = pd.read_csv(base / (src + "-combined-groups.csv"))
    start = root / (name + "-starts.txt")
    cols = "swap circ freq ecc mean ax ay az bx by bz".split()
    q = q[q.loss < 60.0]
    np.savetxt(
        start, np.column_stack([q.index, q[cols]]), fmt=["%d"] * 3 + ["%.16g"] * 9
    )
    d = pd.read_csv(base / (src + "-visits.csv"))
    f = pd.concat([work(src, name, code, start, d) for code in orders])
    f.to_csv(root / (name + "-best.csv"), index=False)


if __name__ == "__main__":
    search(*sys.argv[1:])
