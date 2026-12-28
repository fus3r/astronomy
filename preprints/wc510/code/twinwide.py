"""Additional exposures at a different detector location."""

from twinfield import *


def get(tag):
    with np.load(base / (tag + "-wide.npz")) as d:
        x = float(d["x"])
        y = float(d["y"])
        a = d["mat"]
        z = d["SCI"].astype(float)
        r = d["ERR"].astype(float)
        q = d["DQ"].copy()
        j, i = np.indices(z.shape)
        good = (q == 0) & np.isfinite(z) & (np.hypot(j - y, i - x) > 19.0)
        bg = np.nanmedian(z[good])
        s = mad(z[good])
        return (
            dict(
                x=x,
                y=y,
                t=float(d["t"]),
                mjd=float(d["mjd"]),
                sd=s,
                bg=bg,
                xx=a[0, 0],
                xy=a[0, 1],
                yx=a[1, 0],
                yy=a[1, 1],
            ),
            z - bg,
            q,
            r,
        )
