from ellspin import *
from tessvec import vector
from tessdiff import X,Y
def curves(t,ra=None,dec=None):
 obs=vector(21 if t[0]<2460000 else 25)(t)
 d=record(Time(t,scale='tdb',format='jd').utc.jd,0,0,'r',obs)
 assert np.isfinite(d.t).all()
 if ra is not None:
  print('position error',np.percentile(np.hypot((d.ra-ra)*np.cos(np.radians(dec)),d.dec-dec)*3600,[1,50,99]))
 a=pd.read_csv("ellpre.csv")
 p,q=unpack(a.iloc[0]),unpack(a[a.B>0].iloc[0])
 return np.stack([10**(-.4*ell(*inputs(d)[:3],u)) for u in [p,q]],axis=1)-1
def psf(b,dx,dy):
 x,y,s,t,r,e=b[:6]
 u=(dx-x)/s;v=(dy-y)/t;r2=u*u+v*v-2*r*u*v
 g=np.exp(-r2*.5)+e*np.exp(-r2*.125)
 return g/((1+4*e)*2*np.pi*s*t/np.sqrt(1-r*r))
def fitpsf(data):
 r=data['r'];x,y=data['p'].T;dx=X-x[:,None,None];dy=Y-y[:,None,None]
 j=np.isfinite(r)&(dx**2+dy**2<4**2)
 x,y,f=dx[j],dy[j],r[j]
 def fun(b):
  return f-psf(b,x,y)*b[-1]-b[-2]
 a=least_squares(fun,[0,0,.7,.7,.0,.08,-.05,16],bounds=([-1,-1,.3,.3,-.6,0,-2.,0.],[1,1,1.5,1.5,.6,1,2.,100]),loss='soft_l1')
 print(a.x)
 return a.x[:6]
def extract(d,b,ox=0,oy=0):
 x,y=d['p'].T
 dx=X-x[:,None,None]-ox;dy=Y-y[:,None,None]-oy
 r=d['r']
 pr=psf(b,dx,dy)
 rad=dx**2+dy**2
 var=d['err']**2+(.0015*np.maximum(d['raw']-350,0))**2
 ok=(rad<3.5**2)&np.isfinite(var+r)&(var>.01)
 w=np.where(ok,1./var,0)
 def S(a):return np.sum(a,axis=(1,2))
 mu=S(w*pr)/np.maximum(S(w),1.e-10)
 k=pr-mu[:,None,None]
 den=np.maximum(S(w*k*k),1.e-10)
 flux=S(w*k*np.nan_to_num(r))/den
 sig=1/np.sqrt(den)
 good=(S(pr*ok)>.75)&(S(ok)>12)&(sig<2.8*np.nanmedian(sig))&np.isfinite(d['s'])
 return flux,sig,good
def gains(t,y,w,m,dt=1.):
 # Within-day centering. Fit one extra amplitude per detector, with robust downweighting independent of rotation.
 j=np.floor((t-2457000)/dt).astype(int);j-=j.min()
 def center(x):
  c=np.bincount(j,weights=w*x)/np.maximum(np.bincount(j,weights=w),1.e-9)
  return x-c[j]
 for i in range(2):
  r=center(y)
  s=1.4826*np.median(abs(r))
  w=w*np.minimum(1,3.8*s/np.maximum(abs(r),1.e-7))**2
 y0=center(y)
 x0=np.stack([center(v) for v in m.T],axis=1)
 xy=w[:,None]*y0[:,None]*x0;xx=w[:,None]*x0**2
 amp=np.maximum(xy.sum(0),0)/xx.sum(0)
 imp=2*amp[None]*xy-amp[None]**2*xx
 return amp,imp,s,y0,x0,w,xy,xx
def quick(d,b,xy=(0,0),m=None,verbose=True):
 f,err,ok=extract(d,b,*xy)
 t=d['t']
 if m is None:m=curves(t,d['ra'],d['dec'])
 a,imp,s,y,x,w,xyt,xxt=gains(t[ok],f[ok],1/err[ok]**2,m[ok])
 if verbose:
  print('off,n,med,err,std,amps,gain',xy,ok.sum(),np.round([np.median(f[ok]),np.median(err[ok]),s],3),a.round(3),imp.sum(0).round(2))
 return a,imp,s,y,x,w,xyt,xxt
if __name__=='__main__':
 d=dict(np.load('diff43_4_3_2474.npz'))
 b=fitpsf(d)
 m=curves(d['t'],d['ra'],d['dec'])
 for v in [b,[0,0,.7,.7,0.,0.]]:
  for xy in [(0,0),(4,0),(-4,0),(0,4),(0,-4)]:quick(d,v,xy,m)
