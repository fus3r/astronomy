"""Light-time and line of sight for relative astrometry, observer at the geocenter."""

import pandas as pd, numpy as np, sys


def parse(fn):
    raw = fn.read_text().split("$$SOE")[1].split("$$EOE")[0]
    return np.array([i.split(",") for i in raw.strip().splitlines()])[
        :, [1, 4, 5, 6, 7, 8, 10, 12, 16, 17, 18]
    ].astype(float)


from twinorbit import base
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
AU = 149597870.70
C = 299792.458
MAS = 180.0 * 3600.0 * 1000.0 / np.pi


def get(mjd, label, cmd="523764;"):
    rows = []
    for i in range(0, len(mjd), 32):
        fn = base / f"ephem{label}-{i}.txt"
        vals = parse(fn)
        rows.extend(
            vals[np.argmin(abs((mjd[i : i + 32] + 2400000.5)[:, None] - vals[:, 0]), 1)]
        )
    q = pd.DataFrame(rows, columns="jd ra dec dra ddec vmag rh delta sun v nu".split())
    assert np.max(abs(mjd + 2400000.5 - q.jd)) < 1e-6
    q["mjd"] = mjd
    q["tdb"] = Time(mjd, format="mjd", scale="utc").tdb.mjd - q.delta * AU / (
        C * 86400.0
    )
    q["kmmas"] = q.delta * AU / MAS
    return q


if __name__ == "__main__":
    d = pd.read_csv(base / "selection.csv")
    d = d[d.role.isin(["study", "reserved"])].sort_values("t_min")
    days = Time(
        np.array(["2018-12-01T00:00:00", "2018-12-01T12:00:00", "2018-12-02T00:00:00"])
    ).mjd
    dates = np.r_[days, ((d.t_min + d.t_max) / 2).values]
    q = get(dates, "wc")
    q["obs_id"] = ["dec1", "dec1mid", "dec2"] + d.obs_id.tolist()
    q["visit"] = ["2018"] * 3 + d.visit.tolist()
    q.to_csv(base / "ephem.csv", index=False)
    print(
        q[["visit", "mjd", "tdb", "ra", "dec", "vmag", "rh", "delta", "kmmas"]]
        .groupby("visit")
        .median()
        .round(5)
        .to_string()
    )
