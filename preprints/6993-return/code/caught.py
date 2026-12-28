"""Catalog positions and stellar centroids for each ZTF field."""
import numpy as np
import pandas as pd
from native import tangent
from scipy.spatial import cKDTree
from functools import lru_cache

@lru_cache(maxsize=3)
def stars(night):
 out=[]
 for label in ['gaia','ps']:
  out.append(pd.read_csv(data/f'{night}{label}.csv',dtype={'id':str}))
 return out
def refs(t):
 gaia,ps=stars(t.night)
 g=tangent(gaia.RA_ICRS.to_numpy(),gaia.DE_ICRS.to_numpy(),t.ra,t.dec)
 g+=gaia[['pmRA','pmDE']].fillna(0.).to_numpy()*(t.jd-2457389.)/365250.
 u=tangent(ps.RAJ2000.to_numpy(),ps.DEJ2000.to_numpy(),t.ra,t.dec)
 gg=gaia.Gmag.to_numpy()
 mag=ps[['rmag','imag','gmag','zmag']].min(axis=1).fillna(23.).to_numpy()
 psv=np.stack([ps.rmag,ps.imag,ps.gmag],axis=-1)
 dd,ii=cKDTree(u).query(g)
 psv=psv[ii]
 psv[dd>2.]=np.nan
 return g,gg,u,mag,psv
def cent(a,xc,yc,seeing):
 k=max(3,int(np.ceil(1.65*seeing)))
 x0,y0=round(xc),round(yc)
 if min(x0,y0)<k or min(a.shape[1]-1-x0,a.shape[0]-1-y0)<k:return xc,yc,np.nan
 yy,xx=np.mgrid[y0-k:y0+k+1,x0-k:x0+k+1]
 im=a[yy,xx]
 s2=max(.85,seeing*.50)**2
 for j in range(10):
  r=(xx-xc)**2+(yy-yc)**2
  mask=r<6*s2
  w=np.where(mask,np.exp(-.5*r/s2)*im,0.)
  if not w.sum()>0:return x0,y0,np.nan
  x,y=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
  if np.hypot(x-xc,y-yc)<.003:break
  xc,yc=x,y
 return x,y,np.nanmax(im[mask])
