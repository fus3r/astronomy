"""Event-epoch projection and Gaia motion geometry. UTC event, TCB rates."""

from epochassess import *
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

when = Time("2018-12-01T12:21:23", scale="utc")


def geo():
    u = pd.read_csv(D / "target13-used.csv")
    src, tab = next(opened("object-astrometry"))
    assert src == TARGET
    a = pd.DataFrame(
        dict(
            tid=tab["transit_id"].astype(np.int64),
            tcb=2010.0
            + (
                np.array(
                    [w[4] if len(w) > 4 else np.nan for w in tab["obs_time_tcb"]], float
                )
                + tab["obs_time_bary_corr"].astype(float)
            )
            / (1.0e9 * 365.25 * 86400.0),
            ang=np.array(
                [w[4] if len(w) > 4 else np.nan for w in tab["scan_pos_angle"]], float
            ),
            pf=tab["parallax_factor_al"].astype(float),
        )
    )
    d = u.merge(a, how="left", on="tid", validate="one_to_one")
    assert np.isfinite(d.pf).all() and max(abs(d.ang - d.angle)) < 0.005
    theta = np.deg2rad(d.angle.to_numpy())
    xy = np.array([np.sin(theta), np.cos(theta)]).T
    ra, dec = np.deg2rad([RA, DEC])
    en = np.array(
        [
            [-np.sin(ra), np.cos(ra), 0.0],
            [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)],
        ]
    )
    # Relative shift from annual parallax at the geocenter on the occultation date.
    position = -en @ get_body_barycentric("earth", when).xyz.value
    projected = -np.sum(
        xy.T
        * (
            en
            @ get_body_barycentric(
                "earth", Time(d.tcb, format="jyear", scale="tcb")
            ).xyz.value
        ),
        axis=0,
    )
    d["approx"] = projected
    d["dp"] = d.pf - xy @ position
    d["dt"] = d.tcb - when.tcb.jyear
    d["nx"] = xy[:, 0]
    d["ny"] = xy[:, 1]
    d["side"] = 0.5 - d.fov % 2
    return d


def geom(d, par=True, acc=False):
    a = d[["nx", "ny"]].to_numpy()
    X = np.column_stack([a, a * d.dt.to_numpy()[:, None]])
    if par:
        X = np.column_stack([X, d.dp])
    if acc:
        X = np.column_stack([X, a * (0.5 * d.dt.to_numpy()[:, None] ** 2)])
    return X


if __name__ == "__main__":
    d = geo()
    print(
        "match",
        len(d),
        "worst pf",
        abs(d.pf - d.approx).max(),
        "angle",
        abs(d.angle - d.ang).max(),
        "days",
        abs(d.tcb - d.year).max() * 365.25,
    )
    print(d[["dt", "ang", "pf", "approx", "dp"]].head().round(5).to_string(index=False))
    d.to_csv(D / "motion.csv", index=False)
    for par, acc in [(False, False), (True, False), (True, True)]:
        X = geom(d, par, acc)
        y = d.res.to_numpy()
        for sel in [d.dt < 10, d.dt > -2, d.dt > -1]:
            M = X[sel].T @ X[sel] / sel.sum()
            Md = np.linalg.inv(np.linalg.inv(M)[:2, :2])
            print(
                par,
                acc,
                sel.sum(),
                "obs",
                round(y[sel].mean(), 2),
                "M",
                Md.round(3).ravel(),
                "limit east",
                1.0 / np.linalg.inv(M)[0, 0],
            )
