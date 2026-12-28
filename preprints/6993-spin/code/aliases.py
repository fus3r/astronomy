"""Refit frequency and phasing on the archival MPC pairs alone. Exploratory."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from predict import DATA, geometry
from score import read_pairs

P0 = 3.897
T0 = 2458700.0
SIGNS = {"retro":-1, "pro":1}

def design(f):
    v = pd.read_csv(DATA/"times.csv",float_precision="round_trip")
    t,u = geometry(v.utc.to_numpy())
    longitude = np.arctan2(u[:,1],u[:,0])/(2*np.pi)
    idx = pd.Index(v.row)
    a = idx.get_indexer(f["first"])
    b = idx.get_indexer(f["last"])
    assert min(a.min(),b.min()) >= 0
    return t-T0,longitude,a,b

def weights(f):
    groups = f.groupby(["site","band","date"],sort=False)
    n = groups.date.transform("size")
    count = groups.ngroup().groupby(f.date).transform("nunique")
    return (1/(n*count)).to_numpy()

def matrix(angle, harmonics):
    return np.column_stack([fun(k*angle) for k in harmonics for fun in (np.cos,np.sin)])

def gridfit(y,w,info,sign,k,freq):
    # Project each candidate waveform on within-night differences.
    t,l,a,b = info
    strength = np.empty(len(freq))
    for j in range(0,len(freq),32):
        angle = 2*np.pi*(freq[j:j+32,None]*t - sign*l)
        H = np.stack([fun(h*angle) for h in k for fun in (np.cos,np.sin)],axis=-1)
        X = H[:,b,:]-H[:,a,:]
        gram = (X.swapaxes(1,2)*w) @ X
        rhs = X.swapaxes(1,2) @ (w*y)
        coeff = np.linalg.solve(gram,rhs[...,None])[...,0]
        strength[j:j+32] = np.sum(rhs*coeff,axis=1)
    return strength/(w@(y*y))

def find(y,w,info,sign,k,freq):
    power = gridfit(y,w,info,sign,k,freq)
    best = freq[power.argmax()]
    def fun(offset):
        return -gridfit(y,w,info,sign,k,np.array([best+offset*1e-5]))[0]
    fit = minimize_scalar(fun,bounds=(-1,1),method="bounded")
    nu = best+fit.x*1e-5
    t,l,a,b = info
    H = matrix(2*np.pi*(nu*t-sign*l),k)
    X = H[b]-H[a]
    coeff = np.linalg.solve((X.T*w)@X, X.T@(w*y))
    return nu, coeff, -fit.fun, power

def run():
    data = read_pairs()
    info = design(data)
    weights0 = weights(data)
    obs = data.observed.to_numpy()
    freq = 24/P0 + np.linspace(-.01,.01,3201)
    table = []
    profiles = {"rate":freq}
    for model,k in [("double",[2]),("even",[2,4]),("free",[1,2,3,4]),("raw",[2])]:
        y = obs.copy() if model=="raw" else obs.clip(-.6,.6)
        for label,s in SIGNS.items():
            nu,c,power,grid = find(y,weights0,info,s,k,freq)
            print(model,label,24/nu,power,c,flush=True)
            params = {f"{func}{h}":c[2*i+j] for i,h in enumerate(k) for j,func in enumerate(["cos","sin"])}
            table.append(dict(model=model,sense=label,period=24/nu,rate=nu,
                              fraction=power,**params))
            profiles[model+"_"+label]=grid
    pd.DataFrame(table).fillna(0).to_csv("aliases.csv",index=False)
    pd.DataFrame(profiles).to_csv("profiles.csv",index=False)

if __name__=="__main__":
    run()
