"""Calculate the expected trailing direction without using any measured fragment offset."""
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
from astropy.time import Time
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent


def directions():
    from gibgeo import AU, DAY, Geometry, gm, gravity, day

    g = Geometry()
    sky = g.observer(Time(["2014-08-26T10:00:00"], scale="utc").jd)
    t = sky["emit"][0]
    a, d = np.deg2rad([sky["ra"][0], sky["dec"][0]])
    east = np.array([-np.sin(a), np.cos(a), 0])
    north = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])

    def angle(x):
        return np.rad2deg(np.arctan2(x @ east, x @ north)) % 360

    tide = gravity(g.body)

    def motion(t, y):
        # Linear response to outward solar radiation pressure, per unit beta at beta = 0.
        r = g.body(t)
        radiation = gm["sun"] * DAY**2 / AU**3 * r / np.linalg.norm(r)**3
        return np.r_[y[3:], tide(t) @ y[:3] + radiation]

    print(f"Projected negative orbital velocity  {angle(-g.body(t, 1)):.3f} deg")
    for date in ["2011-06-20", "2011-07-07", "2011-08-15"]:
        solution = solve_ivp(motion, (day(date), t), np.zeros(6), method="DOP853",
                             rtol=1e-10, atol=1e-11)
        assert solution.success
        print(f"Zero-speed dust released {date}  {angle(solution.y[:3, -1]):.3f} deg")


if __name__ == "__main__":
    start = Path.cwd()
    sys.path.insert(0, str(HERE.parent / "code"))
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            Path("gibbs").mkdir()
            for p in (HERE.parent / "data").glob("*-vectors.csv.gz"):
                shutil.copyfile(p, Path("gibbs") / p.name)
            directions()
        finally:
            os.chdir(start)
