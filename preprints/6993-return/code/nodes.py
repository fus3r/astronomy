"""Per-node response without a prescribed grain brightness law. Exploratory extension."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from camera import (SHIFTS, WIDTHS, PROFILES, fixed, rotate, blocks, extent,
                    edges, source, loc, crop, light)

def build(t,offsets=SHIFTS,normals=(1.,)):
    old = blocks(t.night)!="active"
    p,nominal = extent(t,old)
    z = source(t)
    sky = next(loc(t,z,nstar=0))
    u,v,f,d,ap = crop(t,z,sky,far=105*t.km)
    live = (u*u+v*v<113**2)&(u*u+v*v>=100)&np.isfinite(f)
    u,v,f,d = [a[live] for a in (u,v,f,d)]
    x,y = rotate(u,v,p["side"])
    sx,sy,w,q,m = fixed(t,x,y,f,d,nominal,ap)
    band = np.searchsorted(edges,sx,side="right")-1
    assert (band>=0).all() and (band<5).all()
    # On a monotone track, the light function interpolates brightness along x.
    # Split each pixel between its two bracketing beta nodes. Keep the
    # empirical across-track profile fixed for that track and width.
    models = []
    for normal,shift in product(normals,offsets):
        info,g = extent(t,old,shift,normal=normal)
        assert info["monotone"] and info["age"]>0
        xx,yy = rotate(sx,sy,info["ang"]-p["ang"])
        xp,yp,_,sd,beta = g.T
        deriv = np.maximum(np.gradient(xp,np.log(beta)),.1)
        l = np.clip(np.searchsorted(xp,xx)-1,0,len(xp)-2)
        frac = (xx-xp[l])/(xp[l+1]-xp[l])
        for width,profile in product(WIDTHS,PROFILES):
            model = np.column_stack((xp,yp,np.ones_like(xp),sd*width,beta))
            b = w*ap*light(xx,yy,model,t,profile=="broad")
            start = len(xp)*band+l
            c = np.bincount(start,weights=b*(1.-frac),minlength=5*len(xp))
            c += np.bincount(start+1,weights=b*frac,minlength=5*len(xp))
            models.append(c.reshape(5,len(xp))/deriv)
    return np.concatenate(models,axis=1), beta, m, q

def run():
    frame = pd.read_csv("frames.csv")
    active = frame.loc[frame.block=="active","nu"]
    frame = frame[(frame.band=="zr")&frame.nu.between(active.min(),active.max())]
    sample = pd.concat([pd.read_csv("ztf/work"+part+".csv")
                        for part in ("previous","early","reserved")])
    data,order = [],[]
    for t in sample[sample.tag.isin(frame.tag)].itertuples():
        a,beta,m,q = build(t)
        row = frame[frame.tag==t.tag].iloc[0]
        np.testing.assert_allclose([m,q],[row.m,row.q],atol=1e-8,rtol=1e-9)
        data.append(a)
        order.append(t.tag)
    assert list(frame.tag)==order
    b = np.array(data)
    # Check every column of the 270-model calculation in the r subset.
    response = pd.read_csv("response.csv.gz")
    grid = list(product(SHIFTS,WIDTHS,PROFILES))
    H = b.sum(axis=1).reshape(len(order),len(grid),len(beta))
    worst = 0.
    for name,g in response.groupby(["shift","width","profile","power","cutoff"]):
        shift,width,profile,power,cut = name
        field = .25*(beta/.006)**power/(1+(beta/cut)**5)
        pred = H[:,grid.index((shift,width,profile))]@field
        obs = g.set_index("tag").loc[order].response.to_numpy()
        worst = max(worst,np.max(abs(pred-obs)))
    assert worst<1e-8
    print(len(order),"frames",b.shape,"maximum discrepancy",worst)
    np.savez_compressed("nodes.npz",response=b,beta=beta,tag=order)

if __name__=="__main__":
    run()
