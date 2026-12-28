"""Calibrated frames, comparison stars and subtraction of the central profile."""
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates
ROOTZ=Path("ztf")

def orient(e,n,ang):
 ang=np.radians(ang)
 return e*np.sin(ang)+n*np.cos(ang),e*np.cos(ang)-n*np.sin(ang)
def source(t):
 f=(ROOTZ/'cal')/(t.tag+'.npz')
 with np.load(f) as z:
  return [z[k].astype(float) for k in ['east','north','a','gap','stars']]
def loc(t,z,nstar=4,far=90e3):
 e,n,a,g,st=z
 # Subpixel stellar positions from the actual mapped grid.
 yield ('asteroid',0.,0.,t.ap,t.psf)
 if nstar==0:return
 f=st[:,7]
 xx,yy=st[:,5:7].T
 E,N=[map_coordinates(b,[yy,xx],order=1,mode='nearest') for b in (e,n)]
 d=np.hypot(E,N)
 ok=(d>max(65.,far/t.km+11.))&(st[:,1]>12.5)&(st[:,1]<19.3)&(st[:,9]>max(9.,2.15*t.fwhm))
 match=abs(np.log(f/t.ap))
 for i in np.argsort(np.where(ok,match,np.inf))[:nstar]:
  if ok[i]:yield (str(int(st[i,0])),E[i],N[i],f[i],f[i])
def crop(t,z,l,far=90e3):
 e,n,a,g,st=z
 name,E,N,ap,psf=l
 stop=far/t.km+max(16.,5.*t.fwhm)
 i=(abs(e-E)<stop)&(abs(n-N)<stop)
 u,v=orient(e[i]-E,n[i]-N,t.sun)
 r=np.hypot(u,v)
 beta=t.beta
 alpha=t.fwhm*.5/np.sqrt(2.**(1./beta)-1.)
 wing=t.amp*(1.+(r/alpha)**2)**(-beta)
 return u,v,a[i]-psf*wing,g[i],ap
