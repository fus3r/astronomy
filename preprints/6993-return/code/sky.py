"""Make a display stack in angular coordinates. No stack enters the inference."""
from camera import source,loc,crop,rotate,extent,light,REFERENCE
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

def run():
    data = pd.concat([pd.read_csv("ztf/work"+p+".csv") for p in ("previous","early","reserved")])
    tags = np.load("nodes.npz")["tag"]
    xedges,yedges = np.arange(5,111,.5),np.arange(-19,19.5,.5)
    accum = np.zeros((3,2,len(yedges)-1,len(xedges)-1))
    for t in data[data.tag.isin(tags)].itertuples():
        old = t.night<"2026"
        p,track = extent(t,old)
        z = source(t)
        u,v,f,d,ap = crop(t,z,next(loc(t,z,nstar=0)),far=105*t.km)
        x,y = rotate(u,v,p["side"])
        for j in ([0,1] if old else [2]):
            flux = f + ap*REFERENCE*light(x,y,track,t,True) if j==1 else f
            ok = (abs(flux)<4.8)&(d>max(3.,1.5*t.fwhm))&(x>=8.)
            # Subtract a residual constant from the side strips for display only.
            off = ok&(abs(y)>=12)&(abs(y)<19)&(x<106)
            val = flux[ok]-np.median(flux[off])
            for i,rate in enumerate([val*ap*t.scale**2,np.full_like(val,(ap*t.scale**2)**2)]):
                accum[j,i] += np.histogram2d(y[ok],x[ok],bins=(yedges,xedges),weights=rate)[0]
    smooth = gaussian_filter(accum,(0,0,2.4,2.4),mode="constant")
    fields = smooth[:,0]/np.maximum(smooth[:,1],1e-10)
    np.savez_compressed("sky.npz",fields=fields,x=xedges,y=yedges)
    print("Stack percentiles",np.percentile(fields,[1,50,99],axis=(1,2)))

if __name__=="__main__":
    run()
