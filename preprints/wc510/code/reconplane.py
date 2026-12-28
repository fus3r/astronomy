"""Reconstruct the projected observer tracks of the 2018 RECON occultation.
Geometry in the tangent plane, east and north in km. UTC dates.
"""

from reconget import *
from twinorbit import ephem, frame, calculate
from astropy.time import Time
from astropy.coordinates import EarthLocation
from astropy import units as u
from astropy.utils import iers
from io import BytesIO

iers.conf.auto_download = False
T0 = Time("2018-12-01T12:21:23", format="isot", scale="utc")
RA = (6.0 + 5.0 / 60.0 + 33.445345 / 3600.0) * 15.0
DEC = 3.0 + 50.0 / 60.0 + 2.40421 / 3600.0
K = 21.4684
COS = np.cos(np.deg2rad(DEC))
# Centers in Table 8 in the reference plane of the primary star.
A = K * np.array(
    [(33.443414 - 33.447116) * 15000.0 * COS, (2.37912 - 2.266448) * 1000.0]
)
U = K * np.array(
    [(33.443535 - 33.443414) * 15000.0 * COS, (2.39491 - 2.37912) * 1000.0]
)
B = -K * np.array(
    [(33.449535 - 33.447116) * 15000.0 * COS, (2.277498 - 2.266448) * 1000.0]
)


def occultation():
    q = ephem()
    s = q[q.visit == "2018"]
    assert len(s) == 3
    x = s.mjd.to_numpy() - T0.mjd
    # Value at t0 interpolated at quadratic order with an ephemeris spanning one day.
    return pd.DataFrame(
        [
            {
                k: np.polyfit(x, s[k].to_numpy(), 2)[-1]
                for k in ["ra", "dec", "mjd", "dra", "ddec", "kmmas", "tdb"]
            }
        ]
    )


def readphot():
    t = pd.read_csv(root / "figures.csv")
    s = t[t.fig == 3].iloc[0]
    p = root / s.file
    assert hashlib.sha256(p.read_bytes()).hexdigest() == s.sha256
    with tarfile.open(p) as ar:
        buf = ar.extractfile("dbf3.txt").read()
    d = pd.read_csv(
        BytesIO(buf), skiprows=32, names=["site", "jd", "flux", "err"], sep=r"\s+"
    )
    assert (
        len(d) == 5121
        and d.site.nunique() == 12
        and (d.err > 0).all()
        and np.isfinite(d[["jd", "flux", "err"]]).all().all()
    )
    return d


def reconstruct():
    site = pd.read_csv(root / "sites.csv")
    d = readphot().merge(site, on="site", validate="m:1")
    d["id"] = np.arange(len(d))
    d["time"] = (d.jd - T0.jd) * 86400.0
    t = Time(d.jd.to_numpy(), format="jd", scale="utc")
    pos = EarthLocation.from_geodetic(
        d.lon.to_numpy() * u.deg, d.lat.to_numpy() * u.deg, d.height.to_numpy() * u.m
    )
    r, v = pos.get_gcrs_posvel(t)
    axes = frame([RA], [DEC])[0, :2, :]
    rr = r.xyz.to_value(u.km).T @ axes.T
    vv = v.xyz.to_value(u.km / u.s).T @ axes.T
    e = occultation().iloc[0]
    speed = np.array([e.dra, e.ddec]) * e.kmmas / 3.6
    print("speed", speed, np.linalg.norm(speed), "origin", A, "objects", U, "stars", -B)
    d[["x", "y"]] = rr - d.time.to_numpy()[:, None] * speed
    d[["vx", "vy"]] = vv - speed
    d.to_csv(root / "track.csv.gz", index=False)
    return d


def overlap(d, center, radius):
    x = d.x.to_numpy() - center[0]
    y = d.y.to_numpy() - center[1]
    u = d.vx.to_numpy()
    v = d.vy.to_numpy()
    dur = d.exposure.to_numpy()
    den = u * u + v * v
    l = (x * u + y * v) / den
    h = (x * v - y * u) ** 2 / den
    half = np.sqrt(np.maximum(radius * radius - h, 0.0) / den)
    return (
        np.maximum(
            0.0, np.minimum(dur / 2.0, -l + half) - np.maximum(-dur / 2.0, -l - half)
        )
        / dur
    )


def likelihood(d, model):
    return -0.5 * np.sum(((d.flux - model) / d.err) ** 2 + np.log(2 * np.pi * d.err**2))


def check(d):
    m0 = np.ones(len(d))
    print("null", likelihood(d, m0))
    model = m0.copy()
    for i, c in enumerate([A, A + U, A + B, A + B + U]):
        f = overlap(d, c, 90.5 if i % 2 == 0 else 69.0)
        model -= f * (1.0 / 2.1 if i < 2 else 1.1 / 2.1)
        print(
            i,
            [
                (s, len(q), round(q.flux.mean(), 3), round(q.time.mean(), 1))
                for s, q in d[f > 0.05].groupby("site")
            ],
        )
    print("M5", likelihood(d, model), "gain", likelihood(d, model) - likelihood(d, m0))
    print(
        d[(model < 0.8)][["site", "time", "x", "y", "flux", "err"]]
        .assign(expect=model[model < 0.8])
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    check(reconstruct())
