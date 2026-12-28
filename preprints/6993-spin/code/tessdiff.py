"""Local difference photometry on moving-target postage stamps, in native pixels."""
from tessdata import *
import warnings
from scipy.ndimage import gaussian_filter
A=np.arange(17);X,Y=np.meshgrid(A,A)
def refmed(i,frames,p,b,t,good,maxn=24):
 # Reference cadences with the same stars, displaced asteroid
 idx=np.arange(max(0,i-2800),min(i+2801,len(p)))
 v=b[idx]-b[i];w=v+p[idx]-p[i]
 d=np.hypot(*w.T)
 j=idx[(d>=3.3)&(d<=7.35)&good[idx]&(abs(t[idx]-t[i])<3.)]
 if len(j)<4:return
 if len(j)>maxn:j=j[np.linspace(0,len(j)-1,maxn).round().astype(int)]
 x=X-b[j,0,None,None]+b[i,0];y=Y-b[j,1,None,None]+b[i,1]
 u=frames[j[:,None,None],y%17,x%17]
 mask=(x>=0)&(x<=16)&(y>=0)&(y<=16)&((x-p[j,0,None,None])**2+(y-p[j,1,None,None])**2>2.6**2)
 u[~mask]=np.nan
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',RuntimeWarning)
  u+=np.nanmedian(frames[i]-u,axis=(1,2))[:,None,None]
  m=np.nanmedian(u,axis=0)
  m[np.sum(np.isfinite(u),axis=0)<3]=np.nan
 return m
def nuisance(m,f,p):
 # linearize local offsets and scale from the static field
 ok=np.isfinite(m+f)
 m0=np.nan_to_num(m,nan=np.nanmedian(m))
 a,b=np.gradient(m0)
 x,y=p
 r2=(X-x)**2+(Y-y)**2
 fit=ok&(r2>2.6**2)
 if fit.sum()<38:return
 k=np.column_stack([np.ones(289),X.ravel()-8,Y.ravel()-8,m0.ravel()-np.median(m0),a.ravel(),b.ravel()])
 d=(f-m0).ravel()
 weight=fit.ravel()/(np.maximum(m0.ravel(),1))
 j=fit.ravel()
 for _ in range(3):
  w=np.sqrt(weight[j])[:,None]
  c=np.linalg.lstsq(k[j]*w,w[:,0]*d[j],rcond=None)[0]
  r=d-k@c
  s=1.4826*np.median(np.abs(r[j]))
  weight*=np.minimum(1,2*s/np.maximum(np.abs(r),1.e-5))**2
 return np.where(ok,r.reshape(17,17),np.nan),s
def residuals(data,frames=None):
 key,t,p,q,c=data
 good=q['QUALITY']==0
 b=basepos(t,p,c)
 if frames is None:frames=q['FLUX'].astype(float)
 resid=np.full_like(frames,np.nan,dtype=float);noise=np.full(len(q),np.nan)
 for i in np.flatnonzero(good):
  m=refmed(i,frames,p,b,t,good)
  if m is None:continue
  a=nuisance(m,frames[i],p[i])
  if a is not None:resid[i],noise[i]=a
 return resid,noise
def save(n):
 for data in products(n):
  key,t,p,q,c=data
  r,s=residuals(data)
  print(key,'N',len(t),'ok',np.isfinite(s).sum(),'noise',np.round(np.nanpercentile(s,[15,50,85]),2))
  np.savez_compressed('diff'+key+'.npz',t=t,p=p,r=r,s=s,c=c,err=q['FLUX_ERR'],raw=q['FLUX'],ra=q['TGT_RA'],dec=q['TGT_DEC'])
  print(np.nanmedian(r,axis=0)[4:13,4:13].round(1))
if __name__=='__main__':
 for n in sys.argv[1:]:save(int(n))
