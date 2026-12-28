"""Evaluate HST-only solutions on the reserved visit and the occultation date."""

from twinorbit import *


def forecast(z):
    h = ephem()
    visits = h.groupby("visit").mean(numeric_only=True).reset_index()
    dest = visits[visits.visit.isin(["2018", "ifm605"])]
    g = calculate(z, dest)
    f, e, m, a, b = elements(z)
    pole = np.cross(a, b)
    pole /= np.linalg.norm(pole, axis=1)[:, None]
    direction = frame(dest.ra.to_numpy(), dest.dec.to_numpy())[:, 2, :] @ REF.T
    i = np.degrees(np.arccos(np.clip(pole @ direction.T, -1.0, 1.0)))
    w = z.copy()
    for j, key in enumerate(["18", "5"]):
        east, north = g[:, j].T
        w["east" + key] = east
        w["north" + key] = north
        w["sep" + key] = np.hypot(east, north)
        w["pa" + key] = np.degrees(np.arctan2(east, north)) % 360.0
        w["i" + key] = i[:, j]
    return w


def seed(label):
    t = geom(pd.read_csv(base / (label + "-fit.csv")))
    d = pd.read_csv(base / (label + "-visits.csv"))
    predicted = calculate(t, d)
    assert (
        np.max(
            abs(((np.array(d[["e", "n"]])[None] - predicted) ** 2).sum((1, 2)) - t.loss)
        )
        < 1e-5
    )
    scl = (t.mass >= 1.12) & (t.mass <= 15.68) & (t.rp >= 170.0)
    t = t[scl].sort_values("loss")
    # Keep one start per local period, orientation and eccentricity neighborhood.
    t = t.assign(
        zone=np.sign(t.az),
        cycles=np.floor(t.freq * 5 + 0.5),
        span=np.floor(t.ecc * 5 + 0.5),
        i=np.floor(t.incl * 2.0 + 0.5),
    )
    t = t.drop_duplicates(["circ", "zone", "cycles", "span", "i"]).reset_index(
        drop=True
    )
    t = t[t.loss < 42.0].copy()
    print("trial seeds", len(t))
    cols = ["circ", "freq", "ecc", "mean", "ax", "ay", "az", "bx", "by", "bz"]
    np.savetxt(
        base / (label + "-seeds.txt"),
        np.column_stack([np.arange(len(t)), t[cols]]),
        fmt=["%d", "%d"] + ["%.16g"] * 9,
    )
    t = forecast(t)
    t.to_csv(base / (label + "-forecast.csv"), index=False)
    print(
        t[
            [
                "circ",
                "loss",
                "period",
                "ecc",
                "a",
                "mass",
                "rho",
                "incl",
                "sep18",
                "pa18",
                "sep5",
                "pa5",
            ]
        ]
        .head(9)
        .round(3)
        .to_string(index=False)
    )


def report(label):
    s = forecast(geom(pd.read_csv(base / (label + "-draw.csv"))))
    stats = []
    for (branch, sigma), t in s.groupby(["branch", "sigma"]):
        t = t.copy()
        ok = (t.period > 12.5) & (t.period < 13.0)
        for k in [
            "loss",
            "period",
            "ecc",
            "mass",
            "a",
            "incl",
            "east18",
            "north18",
            "sep18",
            "east5",
            "north5",
            "sep5",
            "pa5",
            "i18",
        ]:
            y = t[k].to_numpy()
            if k == "pa5":
                y = (y - 125.0) % 360.0 + 125.0
            row = dict(
                branch=branch,
                sigma=sigma,
                n=len(t),
                inside=ok.mean(),
                near=(t.sep5 < 45).mean(),
                distant=(t.sep5 > 75).mean(),
                occult30=(t.sep18 < 30).mean(),
                key=k,
            )
            row.update(
                dict(
                    zip(
                        ["lo", "p16", "mid", "p84", "hi"],
                        np.quantile(y, [0.025, 0.16, 0.50, 0.84, 0.975]),
                    )
                )
            )
            stats.append(row)
    u = pd.DataFrame(stats)
    u.to_csv(base / (label + "-sensitivity.csv"), index=False)
    print(u[u.key == "sep5"].round(3).to_string(index=False))
    print(
        u[(u.branch == 1) & (u.sigma == 1.5)][["key", "lo", "mid", "hi"]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    for key in sys.argv[2:]:
        globals()[sys.argv[1]](key)
