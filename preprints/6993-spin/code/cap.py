"""Continuum sensitivity calculation for a constant-amplitude two-peak harmonic.

The mathematical bound is conditional on numerical inputs. Geometry and linear
algebra below use binary64. The padding is a stated allowance, not a proof of
rounding in the ephemeris, trigonometric functions or arithmetic.
"""
import numpy as np
import pandas as pd
from aliases import P0, weights, design
from score import read_pairs
from predict import DATA, geometry

def run():
    pairs = read_pairs()
    t, l, a, b = design(pairs)
    t = t - .5*(t.min()+t.max())
    w = weights(pairs)
    v = pd.read_csv(DATA/"times.csv",float_precision="round_trip")
    u = geometry(v.utc.to_numpy())[1]
    slope = np.abs(u[:,2])/np.linalg.norm(u[:,:2],axis=1)
    h = np.tan(np.deg2rad(5.))  # half the cap radius
    tilt = 2*np.arcsin(h*h+2*h*slope)
    dt = 4*np.pi*np.abs(t)
    y = pairs.observed.to_numpy()
    obs = np.column_stack([y.clip(-.6,.6),y])
    obs /= np.sqrt(w @ (obs**2))
    names = ["clipped","raw"]
    limits = np.array([.420,.3806])
    def metrics(centers):
        out = []
        for j in range(0,len(centers),32):
            phase = 4*np.pi*(centers[j:j+32,None]*t - l)
            q = np.stack((np.cos(phase),np.sin(phase)),axis=-1)
            x = q[:,b]-q[:,a]
            gram = (x.swapaxes(1,2)*w) @ x
            sigma = np.sqrt(np.linalg.eigvalsh(gram)[:,0])
            c = x.swapaxes(1,2) @ (w[:,None]*obs)
            rho = np.sqrt(np.sum(c*np.linalg.solve(gram,c),axis=1))
            out.append(np.column_stack([sigma,rho]))
        return np.vstack(out)
    center = 24/P0
    N = 10000
    radius = .01/N
    f = center+radius*np.arange(1-N,N,2)
    result = []
    for level in range(6):
        E = np.sqrt(w@((tilt[a]+tilt[b]+(radius+1e-13)*(dt[a]+dt[b]))**2))+1e-5
        m = metrics(f)
        sigma = m[:,0]-1e-5
        rho = m[:,1:]+1e-6
        upper = rho + E/sigma[:,None]
        valid = np.all(upper < limits,axis=1)
        if np.any(sigma<=E):
            raise ValueError("Rank condition")
        row = dict(level=level,halfwidth=radius,checked=len(f),accepted=valid.sum(),
                   E=E,min_sigma=sigma.min())
        for i,k in enumerate(names):
            row[k+"_max_grid"]=rho[:,i].max()
            row[k+"_upper"]=upper[valid,i].max(initial=0)
            row[k+"_all"]=upper[:,i].max()
        result.append(row)
        print(row,flush=True)
        if valid.all():
            break
        radius /= 4
        f = (f[~valid,None]+radius*np.array([-3,-1,1,3])).ravel()
    if not valid.all():
        raise ValueError("Open intervals")
    tab = pd.DataFrame(result)
    if sum(int(r["accepted"])*4**(5-int(r["level"])) for r in result)!=N*4**5:
        raise ValueError("Incomplete partition")
    tab.to_csv("cap.csv",index=False)

if __name__=="__main__":
    run()
