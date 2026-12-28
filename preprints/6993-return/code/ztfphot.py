"""Calibrate Palomar images at the expected station-specific position of (6993)."""
from pathlib import Path
from astropy.wcs import WCS, FITSFixedWarning
from astropy.io import fits
import numpy as np
import pandas as pd
import sys
import warnings
warnings.filterwarnings("ignore",category=FITSFixedWarning)
zbase=Path("ztf")
import caught
from native import tangent,mad
from scipy.spatial import cKDTree
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares
from astropy import log
log.setLevel('ERROR')
from lcodynamics import geom
from rotation import record,phase
from ellspin import ell,unpack
cal=zbase/'cal'
cal.mkdir(exist_ok=True)
def source(t):return zbase/t.season/(t.tag+'.fits')
def place(t):return cal/(t.tag+'.npz')
def photo(d):
 d=d.copy()
 y=record(d.jd.to_numpy(),np.zeros(len(d)),0.,'G')
 t=y.t.to_numpy()
 v=y[['x','y','z']].to_numpy()
 p=unpack(pd.read_csv("ellpre.csv").iloc[0])
 alpha=y.alpha.to_numpy()
 m=ell(t,v,alpha,p)
 d['hg']=5*np.log10(y.rh.to_numpy()*y.delta.to_numpy())+phase(alpha,p[6])
 d['amp0']=m
 d['predict']=d.hg+m+d.filtercode.map({'zr':p[9],'zg':p[8],'zi':p[9]-.27})
 d['alpha']=np.degrees(alpha)
 d['delta']=d.dist
 d['source']='ztf'
 return d
def starpos(t,w,raw,a,X,Y,scale,seeing):
 caught.data=zbase/'stars'
 g,mag,ps,pm,psv=caught.refs(t)
 dx,dy=np.array([[X+1,Y],[X,Y+1]]).T
 lin=tangent(*w.all_pix2world(dx,dy,0),t.ra,t.dec)
 pos=g@np.linalg.inv(lin)+[X,Y]
 ds=cKDTree(g).query(g,k=2)[0][:,1]
 units=[]
 for idx in np.argsort(mag):
  x,y=pos[idx]
  if not (12.<mag[idx]<19.3 and ds[idx]>max(9.,3.*seeing) and np.linalg.norm(g[idx])>26.):continue
  if min(x,y,a.shape[1]-x,a.shape[0]-y)<16:continue
  xx,yy,peak=caught.cent(a,x,y,seeing/scale)
  if not (peak>11. and np.hypot(xx-x,yy-y)*scale<1.6):continue
  if not np.isfinite(a[round(yy)-3:round(yy)+4,round(xx)-3:round(xx)+4]).all():continue
  units.append((xx,yy,peak,idx))
  if len(units)>=70:break
 if not len(units):raise ValueError('no reference stars')
 x,y,peak,idr=np.array(units).T
 ii=idr.astype(int)
 obs=tangent(*w.all_pix2world(x,y,0),t.ra,t.dec)
 correction=g[ii]-obs
 off=np.median(correction,axis=0)
 en=np.linalg.norm(correction-off,axis=1)
 rms=np.median(en)
 use=en<max(.2,2.4*rms)
 rot=np.zeros((2,2))
 if use.sum()>=10:
  A=np.column_stack([np.ones(len(obs)),obs])
  B=np.linalg.lstsq(A[use],correction[use],rcond=None)[0]
  if np.linalg.norm(B[1:,:])<.003:
   rot=B[1:,:];off=B[0]
 rx=np.linspace(0,a.shape[1]-1,11);ry=np.linspace(0,a.shape[0]-1,11)
 xx,yy=np.meshgrid(rx,ry)
 theta=tangent(*w.all_pix2world(xx.ravel(),yy.ravel(),0),t.ra,t.dec)
 theta=theta+off+theta@rot
 e,n=[RectBivariateSpline(ry,rx,k.reshape(len(ry),len(rx)))(np.arange(a.shape[0]),np.arange(a.shape[1])) for k in theta.T]
 c0=np.array([X,Y])-off@np.linalg.inv(lin)
 gd=np.linalg.norm(g,axis=1)
 pdist=np.linalg.norm(ps,axis=1)
 close=np.min(np.r_[gd[mag<20.],pdist[pm<20.3],1e3])
 pts=np.column_stack([x,y,peak,ii,mag[ii],psv[ii],ds[ii]])[use]
 dist=np.zeros_like(a)+80.
 for xy,lum in [(ps,pm),(g,mag)]:
  for (east,north),m in zip(xy,lum):
   if not m<21.7:continue
   ix,iy=np.round((np.array([east,north])-off)@np.linalg.inv(lin)+[X,Y]).astype(int)
   b=1.+.040*max(0.,19.5-m)**2
   l=round(11.*b/scale)+4
   if ix<-l or iy<-l or ix>a.shape[1]+l or iy>a.shape[0]+l:continue
   sub=np.s_[max(0,iy-l):iy+l+1,max(0,ix-l):ix+l+1]
   dist[sub]=np.minimum(dist[sub],np.hypot(e[sub]-east,n[sub]-north)/b)
 return e,n,c0,rms,off,pts,close,dist
def moffat(par,r):
 amp,fwhm,beta=par
 al=fwhm/(2*np.sqrt(2**(1/beta)-1.))
 return amp*(1.+(r/al)**2)**-beta
def starpsf(a,e,n,scale,seeing,pts):
 samples=[];measure=[]
 for xx,yy,p0,j,mag,rmag,imag,gmag,sep in pts:
  xi,yi=int(round(xx)),int(round(yy))
  sl=np.s_[yi-15:yi+16,xi-15:xi+16]
  row,col=np.mgrid[yi-15:yi+16,xi-15:xi+16]
  seg=a[sl]
  r1=np.hypot(row-yy,col-xx)*scale
  ref=(r1>10.)&(r1<14.)
  if np.isfinite(seg[ref]).sum()<30:continue
  bg=np.nanmedian(seg[ref])
  ss=seg-bg
  f=np.nansum(ss[r1<6.])
  ok=np.isfinite(ss)&(r1<max(2.4*seeing,5.))
  if not f>52.:continue
  samples.append([r1[ok],ss[ok]/f,np.full(ok.sum(),f),np.full(ok.sum(),p0)])
  measure.append((j,mag,rmag,imag,gmag,xx,yy,f,p0,sep,e[yi,xi],n[yi,xi],bg))
 if not len(samples):raise ValueError("no PSF stars")
 rs,fs,ms,pk=[np.concatenate([s[i] for s in samples]) for i in range(4)]
 def cost(par):
  zz=moffat(par,rs)
  return (fs-zz)/np.hypot(1/ms,.14*zz)
 fit=least_squares(cost,[np.median(pk/ms),seeing,2.8],bounds=([.001,.8,1.3],[1.,9.,8.]),loss='soft_l1',max_nfev=60)
 return fit.x,np.array(measure)
def colors(t,measure,head,noise):
 rmag,imag,gmag=measure[:,2:5].T
 col=head.get('PCOLOR','g-R').strip().lower()
 gm=col.startswith('g')
 c=gmag-rmag if gm else rmag-imag
 m=dict(zr=rmag,zg=gmag,zi=imag)[t.filtercode]
 z=m+2.5*np.log10(measure[:,7]*noise)-head['CLRCOEFF']*c
 ok=(m<18.)&(m>13.)&(measure[:,9]>10.)&(abs(z-head['MAGZP'])<.35)&(c>-.3)&(c<1.8)
 d=z[ok]
 zp=head['MAGZP'] if len(d)<3 else np.median(d)
 return dict(refzp=zp,zpsig=mad(d) if len(d)>1 else np.nan,nzp=len(d),cname=col,clr=head['CLRCOEFF'],zpc=zp+head['CLRCOEFF']*(.57 if gm else .27))
def frame(t):
 raw,h=fits.getdata(source(t),header=True)
 a=raw.astype(float)
 w=WCS(h)
 X,Y=w.all_world2pix([[t.ra,t.dec]],0)[0]
 scale=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600.
 seeing=h['SEEING']*scale
 if not np.isfinite(seeing) or seeing<.9 or seeing>9.:seeing=2.4
 sk=np.nanmedian(a);noise=mad(a)
 if not (noise>0 and np.isfinite(X+Y)):raise ValueError("background")
 a[(a<=0)|(a>h.get('SATURATE',60000.)*.88)]=np.nan
 a=(a-sk)/noise
 e,n,c0,rms,off,pts,close,dist=starpos(t,w,raw,a,X,Y,scale,seeing)
 par,st=starpsf(a,e,n,scale,seeing,pts)
 c=colors(t,st,h,noise)
 amp,fwhm,beta=par
 r=np.hypot(e,n)
 disc=r<6.
 bg=np.nanmedian(a[(r>36.)&(r<120.)&(dist>max(3.,1.4*seeing))])
 a-=bg
 ap=np.nansum(a[disc])
 cx,cy,cpeak=caught.cent(a,*c0,seeing/scale)
 shift=np.hypot(cx-c0[0],cy-c0[1])*scale
 kk=disc&np.isfinite(a)
 xx=e[kk];yy=n[kk]
 if kk.sum()<10:raise ValueError('coverage')
 def obj(p):return a[kk]-p[0]*moffat(par,np.hypot(xx-p[1],yy-p[2]))-p[3]
 fit=least_squares(obj,[ap,0.,0.,0.],loss='soft_l1',f_scale=2.,max_nfev=30)
 f0,sx,sy,bias=fit.x
 wt=ap/np.sqrt(np.sum(disc))
 meta=dict(tag=t.tag,scale=scale,noise=noise,sky=sk,filter=h.get('FILTER'),magzp=h['MAGZP'],air=h['AIRMASS'],ref=len(st),astro=rms,e0=off[0],n0=off[1],ap=ap,weight=wt,cpeak=cpeak,dcent=shift,sep=close,amp=amp,beta=beta,fwhm=fwhm,seeing=seeing,psf=f0,bc=bias,errastro=np.hypot(sx,sy),dx=sx,dy=sy,cover=np.mean(np.isfinite(a[disc])),mask=np.mean(dist<max(3.,1.4*fwhm)),local=bg,**c)
 np.savez_compressed(place(t),east=e.astype('f4'),north=n.astype('f4'),a=a.astype('f4'),gap=dist.astype('f4'),stars=st,**meta)
 return meta
def measure(t):
 if place(t).exists():
  with np.load(place(t)) as z:return {k:z[k].item() for k in z.files if k not in ('east','north','a','gap','stars')}
 return frame(t)
def select(key):
 season='active' if key in ['early','reserved','late'] else key
 if key=='active':raise KeyError('use separate time blocks')
 d=photo(pd.read_csv(zbase/(season+'.csv')))
 if key=='early':return d[d.night<'2026-07-16']
 if key=='reserved':return d[d.night.between('2026-07-16','2026-08-31')]
 if key=='late':return d[d.night>'2026-08-31']
 return d
def run(key):
 d=select(key);rows=[]
 for t in d.itertuples():
  if not source(t).exists():continue
  try:rows.append(measure(t))
  except ValueError as ex:print('skip',t.tag,str(ex))
 if not rows:return
 q=d.merge(pd.DataFrame(rows),on='tag')
 q['mag']=q.zpc-2.5*np.log10(q.ap.clip(lower=1.e-3)*q.noise)
 q['psfmag']=q.zpc-2.5*np.log10(q.psf.clip(lower=1.e-3)*q.noise)
 q['obsdiff']=q.mag-q.predict
 q['psfdiff']=q.psfmag-q.predict
 q['usable']=(q.weight>5)&(q.errastro<1.2)&q.fwhm.between(1.,5.8)&(q.cover>.91)&(q.ref>=3)&(q.astro<.35)&(q.sep>np.maximum(q.fwhm*1.6,6.))&(q.psf/q.ap).between(.48,1.6)&(q.margin>10.)
 q['period']=q.night.str[:7]
 q['survey']='ztf'
 q['km']=q.delta*149597870.7/206264.806
 q['group']=key
 q.to_csv(zbase/('work'+key+'.csv'),index=False)
 print(key,len(d),len(q),q.usable.sum(),q[q.usable].groupby('period')[['obsdiff','psfdiff','errastro','fwhm','mask','weight']].median().round(3).to_string(),flush=True)
 return q
if __name__=='__main__':
 for key in sys.argv[1:]:run(key)
