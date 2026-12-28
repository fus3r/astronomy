"""Recompute the signed measurements and inject dust on the predicted trajectory.

Run in the replay directory after ztfphot.py. No post-August 2026 images are used.
"""
from itertools import product
import numpy as np
import pandas as pd
from fliptest import blocks, extent, light, line, edges, source, loc, crop

SHIFTS = (-30,-12,0,12,30)
WIDTHS = (.5,1.,2.)
POWERS = (-.2,.3,.8)
CUTOFFS = (.04,.075,.15)
PROFILES = ("Gaussian","broad")
SCALES = (0.,.05,.2,.5,1.)
REFERENCE = .7787664294031326

def rotate(u,v,degrees):
    c,s = np.cos(np.deg2rad(degrees)),np.sin(np.deg2rad(degrees))
    return u*c+v*s,-u*s+v*c

def fixed(t,x,y,f,d,tracks,ap):
    """Weights of a unit-amplitude least squares fit. Check against the first estimator."""
    width = max(11.,3.8*t.fwhm)
    select = ((x>=edges[0]) & (x<edges[-1]) & (abs(y)<width)
              & (d>max(3.,1.5*t.fwhm)) & (abs(f)<4.8))
    first = line(x,y,f,d,t,ap,0,tracks)
    ok = [r["lo"] for r in first]
    select &= np.isin(edges[np.clip(np.searchsorted(edges,x,side="right")-1,0,4)],ok)
    x,y,f = x[select],y[select],f[select]
    h = ap*light(x,y,tracks,t)
    w = np.zeros_like(h)
    for lo,hi in zip(edges[:-1],edges[1:]):
        if lo not in ok:
            continue
        j = (x>=lo)&(x<hi)
        design = np.column_stack((np.ones(j.sum()),(x[j]-lo)/(hi-lo),y[j]/width))
        w[j] = h[j]-design@np.linalg.lstsq(design,h[j],rcond=None)[0]
    np.testing.assert_allclose([w@f,w@w],[sum(r[k] for r in first) for k in ("q","m")],
                               atol=1e-8,rtol=1e-9)
    return x,y,w,w@f,w@w

def injections(t,u,v,f,d,ap,shift,tracks,info):
    # Recompute the clip after adding synthetic flux. The inner aperture stays fixed.
    if info["age"]<=10:
        return
    x,y = rotate(u,v,info["side"])
    add = ap*light(x,y,tracks,t,True)
    for fraction in SCALES:
        rows = line(x,y,f+fraction*REFERENCE*add,d,t,ap,0.,tracks)
        if rows:
            yield dict(shift=shift,fraction=fraction,intervals=len(rows),
                       q=sum(r["q"] for r in rows),m=sum(r["m"] for r in rows))

def response(t,x,y,w,ap,shift,g,delta):
    # Project one component at a time through the same linear filter.
    x,y = rotate(x,y,delta)
    xp,yp,_,sd,beta = g.T
    deriv = np.maximum(np.gradient(xp,np.log(beta)),.1)
    for width,power,cutoff in product(WIDTHS,POWERS,CUTOFFS):
        bright = .25*(beta/.006)**power/(1+(beta/cutoff)**5)
        model = np.column_stack((xp,yp,bright/deriv,sd*width,beta))
        for profile in PROFILES:
            z = ap*light(x,y,model,t,profile=="broad")
            yield dict(shift=shift,width=width,power=power,cutoff=cutoff,profile=profile,
                       response=w@z)

def run():
    frames,tests,projections = [],[],[]
    for tab in ("previous","early","reserved"):
        data = pd.read_csv("ztf/work"+tab+".csv")
        for t in data[data.usable].itertuples():
            when = blocks(t.night)
            if when not in ("east","west","active"):
                continue
            old = when!="active"
            p,nominal = extent(t,old)
            z = source(t)
            sky = next(loc(t,z,nstar=0))
            u,v,f,d,ap = crop(t,z,sky,far=105*t.km)
            live = (u*u+v*v<113**2)&(u*u+v*v>=100)&np.isfinite(f)
            u,v,f,d = [a[live] for a in (u,v,f,d)]
            x,y = rotate(u,v,p["side"])
            sx,sy,w,q,m = fixed(t,x,y,f,d,nominal,ap)
            assert m>0
            frames.append(dict(tag=t.tag,night=t.night,block=when,band=t.filtercode,
                               nu=t.nu,ap=ap,pa=p["ang"],q=q,m=m))
            for shift in SHIFTS:
                info,track = extent(t,old,shift)
                assert info["monotone"] and info["age"]>0
                if old:
                    tests.extend(dict(tag=t.tag,**r) for r in injections(t,u,v,f,d,ap,shift,track,info))
                projections.extend(dict(tag=t.tag,**r) for r in
                                   response(t,sx,sy,w,ap,shift,track,info["ang"]-p["ang"]))
        print("Finished",tab,len(frames),flush=True)
    pd.DataFrame(frames).to_csv("frames.csv",index=False)
    pd.DataFrame(tests).to_csv("injections.csv.gz",index=False)
    pd.DataFrame(projections).to_csv("response.csv.gz",index=False)

if __name__=="__main__":
    run()
