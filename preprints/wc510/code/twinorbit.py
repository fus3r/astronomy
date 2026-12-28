"""Orbit search utilities. Local basis is sky east, north, then outward, at visit 01."""

from pathlib import Path
import numpy as np, pandas as pd, sys, subprocess
from pathlib import Path

base = Path("binary")
DAY = 86400.0
G = 6.67430e-20  # in km^3 / kg / s^2
T0 = 60983.456
BASE = 650.0


def frame(ra, dec):
    a, d = np.deg2rad([ra, dec])
    c, s = np.cos(a), np.sin(a)
    k, h = np.cos(d), np.sin(d)
    return np.array([[-s, c, 0 * s], [-h * c, -h * s, k], [k * c, k * s, h]]).transpose(
        2, 0, 1
    )


REF = frame([109.14573], [2.35683])[0]


def projection(eph):
    return (
        frame(np.asarray(eph.ra), np.asarray(eph.dec))[:, :2, :] @ REF.T
    ) / np.asarray(eph.kmmas)[:, None, None]


def ephem():
    return pd.read_csv(base / "ephem.csv", float_precision="round_trip")


def group(d):
    return (
        d.groupby("visit")[["mjd", "tdb", "ra", "dec", "kmmas", "e", "n"]]
        .mean()
        .reset_index()
    )


def inputs(d, path):
    z = np.column_stack(
        ((d.tdb - T0) / BASE, d[["e", "n"]], projection(d).reshape(-1, 6))
    )
    np.savetxt(path, z, fmt="%.16g", header=str(len(d)), comments="")


def kepler(m, e):
    y = (m + np.pi) % (2 * np.pi) - np.pi
    w = y + 0.85 * e * np.sign(np.sin(y))
    for k in range(10):
        w = w - (w - e * np.sin(w) - y) / (1 - e * np.cos(w))
    assert np.max(abs(w - e * np.sin(w) - y)) < 1e-8
    return np.cos(w) - e, np.sin(w) * np.sqrt(1.0 - e * e)


def elements(z):
    p = z[["ax", "ay", "az"]].to_numpy()
    q = z[["bx", "by", "bz"]].to_numpy()
    return z.freq.to_numpy(), z.ecc.to_numpy(), z["mean"].to_numpy(), p, q


def calculate(z, dates):
    f, e, m, p, q = elements(z)
    y = (dates.tdb.to_numpy() - T0) / BASE
    xx, yy = kepler(2 * np.pi * f[:, None] * y + m[:, None], e[:, None])
    v = xx[:, :, None] * p[:, None, :] + yy[:, :, None] * q[:, None, :]
    return np.einsum("tji,kti->ktj", projection(dates), v)


def geom(z):
    f, e, m, p, q = elements(z)
    a = np.linalg.norm(p, axis=1)
    per = BASE / f
    mass = 4 * np.pi**2 * a**3 / G / (per * DAY) ** 2 / 1e18
    volume = (181.0**3 + 138.0**3) * np.pi / 6.0
    return z.assign(
        period=per,
        a=a,
        rp=a * (1.0 - e),
        mass=mass,
        rho=mass * 1e3 / volume * 1.0e3,
        incl=np.rad2deg(np.arccos(np.clip(np.cross(p, q)[:, 2] / a**2, -1, 1))),
    )
