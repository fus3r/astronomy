"""One-hour differences for a future, independent check of spin phase."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline
from astropy.time import Time
from predict import DATA, unit, curve

def state(body):
    a = np.loadtxt(DATA/("future-"+body+".csv.gz"),delimiter=",",skiprows=1)
    return CubicHermiteSpline(a[:,0],a[:,1:4],a[:,4:],extrapolate=False)

def future():
    body, earth = state("6993"), state("earth")
    jd = np.arange(Time("2027-01-01",scale="tdb").jd,Time("2032-11-25",scale="tdb").jd)
    arrival = np.r_[jd,jd+1/24]
    observer = earth(arrival)
    t = arrival.copy()
    for _ in range(5):
        x = body(t)
        t = arrival - np.linalg.norm(x-observer,axis=1)/173.144632674
    u = -unit(unit(x)+unit(x-observer))
    e = np.deg2rad(23.43929)
    direction = u @ np.array([[1,0,0],[0,np.cos(e),-np.sin(e)],[0,np.sin(e),np.cos(e)]])
    elongation = np.rad2deg(np.arccos((-unit(observer)*unit(x-observer)).sum(axis=1)))
    out = pd.DataFrame({"start_TDB":[d[:10] for d in Time(jd,format="jd",scale="tdb").iso],
                        "min_elong":np.minimum(*np.split(elongation,2))})
    ell = pd.read_csv(DATA/"ellpre.csv")
    fits = pd.read_csv("aliases.csv")
    for name,s in (("retro",-1),("pro",1)):
        m = curve(t,direction,ell[s*ell.B>0].iloc[0])
        out[name] = m[len(jd):]-m[:len(jd)]
        r = fits[(fits.sense==name)&(fits.model=="double")].iloc[0]
        angle = 4*np.pi*r.rate*(t-2458700) - 2*s*np.arctan2(direction[:,1],direction[:,0])
        m = r.cos2*np.cos(angle)+r.sin2*np.sin(angle)
        out["mpc_"+name] = m[len(jd):]-m[:len(jd)]
    out = out[out.min_elong>=115].copy()
    out["separation"] = np.maximum(0, np.maximum(
        out[["retro","mpc_retro"]].min(axis=1)-out[["pro","mpc_pro"]].max(axis=1),
        out[["pro","mpc_pro"]].min(axis=1)-out[["retro","mpc_retro"]].max(axis=1)))
    out.to_csv("forecast.csv",index=False,float_format="%.7f")
    print(out.loc[out.groupby(out.start_TDB.str[:4]).separation.idxmax()].round(4).to_string(index=False))
    return out

if __name__=="__main__":
    future()
