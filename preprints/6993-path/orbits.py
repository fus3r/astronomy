"""Direct check of the stored tracks and a geocentric comparison beyond the fit."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SPIN = ROOT.parent / "6993-spin" / "data"
T0, AU, MU, C = 2461160.5, 149597870700., .0002959122082855911, 173.1446327
RAD = 206264.806247


def vectors(body):
    a = np.loadtxt(SPIN/(body+"-vectors.csv.gz"), delimiter=",", skiprows=1)
    return CubicHermiteSpline(a[:,0], a[:,1:4], a[:,4:7], extrapolate=False)


orbit = vectors("target")
earth = vectors("earth")
fits = pd.read_csv(DATA/"pathfit.csv").set_index(["kind","label"])
models = {"kick":("old","kick"), "square":("old","square"),
          "lag":("joint","lagged-linear"), "fast":("joint","tilted plane"),
          "impulse":("joint","kick")}


def unit(r):
    return r / np.linalg.norm(r,axis=-1,keepdims=True)


def dot(a,b):
    return (a*b).sum(axis=-1)


def particle(beta, emit, model):
    # Integrate displacement relative to the measured parent ephemeris.
    p = fits.loc[models[model]].dropna().to_dict()
    b = beta/.006
    t = T0+p["t"]+p.get("lag2",0.)*(b-1.)
    age = (emit-t)[:,None]
    radial = unit(orbit(t))
    normal = unit(np.cross(radial,orbit(t,1)))
    along = np.cross(normal,radial)
    vel = (p.get("vr",0.)*radial+p.get("vt",0.)*along)*b[:,None]**p.get("pp",1.)
    vel += p.get("vn",0.)*normal*b[:,None]**p.get("power",1.)
    acc = p.get("accel",0.)*normal*b[:,None]**2 * 86400/(100*AU)
    initial = np.hstack([np.zeros_like(vel),vel*86400/AU])

    def g(r):
        return -MU*r/np.linalg.norm(r,axis=1,keepdims=True)**3

    def rhs(s,y):
        dr,dv = np.split(y.reshape(-1,6),2,axis=1)
        r = orbit(t+s*age[:,0])
        da = (1-beta[:,None])*g(r+dr)-g(r)+acc
        return (np.hstack([dv,da])*age).ravel()

    sol = solve_ivp(rhs,(0.,1.),initial.ravel(),method="DOP853",rtol=3e-12,atol=2e-16)
    if not sol.success:
        raise ValueError(sol.message)
    dr,dv = np.split(sol.y[:,-1].reshape(-1,6),2,axis=1)
    return dr,dv+orbit(emit,1)


def project(beta, geometry, model):
    t,dist,los,axis,cross = geometry
    dr,v = particle(beta,t,model)
    ds = dr
    for _ in range(3):
        tau = (dist-np.linalg.norm(los*dist[:,None]+ds,axis=1))/C
        ds = dr+v*tau[:,None]
    scale = RAD/(dist+dot(ds,los))
    return dot(ds,axis)*scale,dot(ds,cross)*scale


def solve(x,beta,g,model):
    # Use first differences of the direct integrator to fix along-tail position.
    beta = beta.copy()
    for _ in range(5):
        xp,y = project(beta,g,model)
        if np.max(abs(xp-x)) < 1e-5:
            return beta,y
        step = 1.e-5*beta
        xt,_ = project(beta+step,g,model)
        beta += step*(x-xp)/(xt-xp)
        if np.any((beta<=0)|(beta>.65)):
            raise ValueError("Path leaves the beta grid")
    raise ValueError("Along-tail coordinate did not converge")


def validate():
    with np.load(DATA/"mixtures.npz") as z:
        select = (z["mode"]=="base") & (z["off"]==0.) & (z["cover"].min(axis=1)>.30)
        rows = z["row"][select]
    d = pd.read_csv(DATA/"pathsztf.csv").iloc[rows]
    prior = ROOT.parent/"6993-return"/"data"/"ztf"
    core = pd.concat([pd.read_csv(f) for f in
                      [prior/"workearly.csv",prior/"workreserved.csv",DATA/"ztf/worklate.csv"]])
    t = core.set_index("tag").loc[d.core]
    a,h,p = np.deg2rad(t[["ra","dec","pa"]].to_numpy().T)
    east = np.column_stack([-np.sin(a),np.cos(a),np.zeros(len(t))])
    north = np.column_stack([-np.cos(a)*np.sin(h),-np.sin(a)*np.sin(h),np.cos(h)])
    axis = east*np.sin(p[:,None])+north*np.cos(p[:,None])
    cross = east*np.cos(p[:,None])-north*np.sin(p[:,None])
    dist = t.dist.to_numpy()
    geometry = (t.jd.to_numpy()+69.184/86400-dist/C,dist,np.cross(east,north),axis,cross)
    table = pd.DataFrame(dict(row=rows))
    for model in models:
        b0 = d["beta" if model in ["kick","square"] else model+"b"].to_numpy()
        b,y = solve(d.x.to_numpy(),b0,geometry,model)
        table[model] = y-d[model].to_numpy()
        print(model,"segments",len(b),"max |dy|",max(abs(table[model])),flush=True)
    return table


def forecast():
    # Coordinates are geocentric, in the ICRF tangent plane, at 00:00 TDB.
    days = pd.date_range("2026-12-29","2027-06-20",freq="7D").strftime("%Y-%m-%d")
    t = Time(days.to_list(),format="iso",scale="tdb").jd
    ts = np.repeat(t,5)
    beta = np.tile([.015,.025,.04,.055,.065],len(t))
    obs = earth(ts)
    emit = ts
    for _ in range(5):
        sight = orbit(emit)-obs
        dist = np.linalg.norm(sight,axis=1)
        emit = ts-dist/C
    los = unit(sight)
    east = unit(np.cross([0.,0.,1.],los))
    north = np.cross(los,east)
    elong = np.rad2deg(np.arccos(dot(los,unit(-obs))))
    # Fix the reference direction from the middle size on L. Compare F at equal
    # distance along that axis, permitting it to assign a different grain size.
    g = (emit,dist,los,east,north)
    e,n = project(beta,g,"lag")
    theta = np.repeat(np.arctan2(e[2::5],n[2::5]),5)
    a = east*np.sin(theta[:,None])+north*np.cos(theta[:,None])
    v = east*np.cos(theta[:,None])-north*np.sin(theta[:,None])
    x = e*np.sin(theta)+n*np.cos(theta)
    y = e*np.cos(theta)-n*np.sin(theta)
    b,f = solve(x,beta,(emit,dist,los,a,v),"fast")
    return pd.DataFrame(dict(day=np.repeat(days,5),elongation_deg=elong,
        distance_au=dist,pa_deg=np.rad2deg(theta)%360,beta_L=beta,beta_F=b,
        x_arcsec=x,y_L_arcsec=y,y_F_arcsec=f,F_minus_L=f-y,
        L_east=e,L_north=n,F_east=x*np.sin(theta)+f*np.cos(theta),
        F_north=x*np.cos(theta)-f*np.sin(theta)))

if __name__=="__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--export",action="store_true",help="write new reference tables")
    args = p.parse_args()
    for name,d in [("direct.csv",validate()),("forecast.csv",forecast())]:
        f = DATA/name
        if args.export:
            d.to_csv(f,index=False)
        pd.testing.assert_frame_equal(pd.read_csv(f),d,check_dtype=False,
                                      check_exact=False,atol=2e-6,rtol=2e-8)
        print("Matched",name)
