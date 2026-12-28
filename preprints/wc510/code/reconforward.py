"""Future tests use published visit clocks alone. No restricted exposures."""

from reconjoin import *
from twineph import get


def epochs():
    d = pd.read_csv(base / "prop.csv", float_precision="round_trip")
    d = d[d.visit.isin(["ifm602", "ifm606", "ifm612"])].copy()
    assert d.visit.nunique() == 3
    d["mjd"] = (d.t_min + d.t_max) / 2.0
    t = d.groupby("visit")[["mjd", "t_obs_release"]].mean().reset_index()
    v = get(t.mjd.to_numpy(), "test")
    v["visit"] = t.visit
    v["release_mjd"] = t.t_obs_release
    v.to_csv(root / "reserved-time.csv", index=False)
    return v


def forecast6(d, name="final6"):
    q = pd.read_csv(root / (name + "-best.csv"))
    z = q.sort_values("loss")
    z = z[(z.circ == 0) & (z.loss < 24.0)].copy()
    r = calculate(z, d)
    cols = ["model", "swap", "loss", "period", "ecc", "mass"]
    for i, tag in enumerate(d.visit):
        e, n = r[:, i].T
        z["east" + tag[-2:]] = e
        z["north" + tag[-2:]] = n
        z["sep" + tag[-2:]] = np.hypot(e, n)
        z["pa" + tag[-2:]] = np.degrees(np.arctan2(e, n)) % 360.0
        cols += ["sep" + tag[-2:], "pa" + tag[-2:]]
    print(z[cols].head(12).round(2).to_string(index=False))
    z.to_csv(root / (name + "-clock.csv"), index=False)


if __name__ == "__main__":
    d = epochs()
    print(
        d[["mjd", "tdb", "ra", "dec", "visit", "release_mjd"]]
        .round(5)
        .to_string(index=False)
    )
    forecast6(d)
