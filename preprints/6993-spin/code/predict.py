"""Forecast the changes of magnitude at archival exposure times, with no magnitudes as input."""
from hashlib import sha256
from pathlib import Path
import itertools
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline
from astropy.time import Time

DATA = Path(__file__).resolve().parents[1] / "data"
DIGEST = "52a5d1063d0eb41f8f91eeb8e526b02d399f71a6fa16f0b99a84c41cd5427c82"
EXCLUDE = {"I41", "T05", "T08", "M22", "W68", "F51", "F52"}

def history(path):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("This is not the December 2026 MPC snapshot.")
    return raw.decode("ascii").splitlines()

def times(lines):
    rows = []
    for i, s in enumerate(lines, 1):
        site = s[77:80]
        if s[14] != "C" or not s[65:70].strip() or site in EXCLUDE:
            continue
        year, month, day = s[15:32].split()
        if not 1996 <= int(year) <= 2025:
            continue
        date = f"{year}-{month}-{int(float(day)):02d}"
        rows.append((i, date, site, s[70].strip() or "-", float(day) % 1))
    obs = pd.DataFrame(rows, columns=["row", "date", "site", "band", "fraction"])
    obs["utc"] = Time(list(obs.date), scale="utc").jd + obs.pop("fraction")
    return obs

def position(name, times):
    v = np.loadtxt(DATA / f"long-{name}.csv.gz", delimiter=",", skiprows=1)
    return CubicHermiteSpline(v[:,0], v[:,1:4], v[:,4:], extrapolate=False)(times)

def unit(v):
    return v / np.linalg.norm(v, axis=1, keepdims=True)

def geometry(utc):
    arrival = Time(utc, format="jd", scale="utc").tdb.jd
    observer = position("earth", arrival)
    t = arrival.copy()
    for _ in range(5):
        body = position("6993", t)
        t = arrival - np.linalg.norm(body - observer, axis=1) / 173.144632674
    u = -unit(unit(body) + unit(body - observer))
    e = np.deg2rad(23.43929)
    direction = u @ np.array([[1,0,0],[0,np.cos(e),-np.sin(e)],[0,np.sin(e),np.cos(e)]])
    return t, direction

def curve(t, direction, row, shift=0.0):
    l, b = np.deg2rad([row.L, row.B])
    x = np.array([-np.sin(l), np.cos(l), 0])
    z = np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    a, d, h = (direction @ np.stack([x, np.cross(z,x), z]).T).T
    p = 2*np.pi*((t-2458700)*(24/row.P) + row.phi + shift)
    r = a*np.cos(p) + d*np.sin(p)
    s = -a*np.sin(p) + d*np.cos(p)
    return -1.25*np.log10((r*row.ba)**2 + s*s + (h*row.ba/row.ca)**2)

def pairs(obs):
    t, u = geometry(obs.utc.to_numpy())
    fits = pd.read_csv(DATA / "ellpre.csv")
    models = [fits[fits.B < 0].iloc[0], fits[fits.B > 0].iloc[0]]
    y = np.stack([curve(t, u, model, phase) for phase in (0, .125) for model in models]).T
    rows = []
    for (date, site, band), frame in obs.groupby(["date","site","band"], sort=True):
        for i,j in itertools.combinations(frame.sort_values("utc").index,2):
            dt = (obs.utc[j] - obs.utc[i])*24
            if 0.25 <= dt <= 6:
                rows.append([date,site,band,obs.row[i],obs.row[j],dt,*list(y[j]-y[i])])
    columns = ["date","site","band","first","last","hours","retro","pro","shiftR","shiftP"]
    out = pd.DataFrame(rows, columns=columns)
    if not np.isfinite(y).all():
        raise ValueError("Missing predicted magnitude")
    return out

if __name__ == "__main__":
    obs = times(history(sys.argv[1])) if len(sys.argv)>1 else pd.read_csv(DATA/"times.csv",float_precision="round_trip")
    if len(sys.argv)>1:
        obs.to_csv(DATA/"times.csv",index=False)
    table = pairs(obs)
    table.to_csv("predictions.csv",index=False,float_format="%.9f")
    print(table.groupby(table.date < "2009").agg({"first":"size","site":"nunique","date":"nunique"}))
