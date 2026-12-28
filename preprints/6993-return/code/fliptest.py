"""One-orbit-back prediction of a switch of the tail direction on ZTF images."""
from returning import *
from prebeam import source,loc,crop,orient
from scipy.special import gammaln
from functools import lru_cache
import sys
ang=np.arange(-180,180,10,dtype=int)
edges=np.array([10.,17.,28.,45.,70.,105.])
@lru_cache(maxsize=12)
def basis(previous,shift,normal=1.):
 q=launch(law['epoch'],previous)+shift
 r=orbit(q);v=orbit(q,1);n=unit(np.cross(r,v))
 beta=np.geomspace(.00001,.24,147)
 vel=v+n*law['vn']*normal*(beta/.006)[:,None]**law['power']*86400/AU
 return q,r,v,n,beta,vel
def extent(t,previous=True,shift=0.,full=False,normal=1.):
 q,r,v,n,beta,vel=basis(previous,shift,normal)
 epoch,sky,dist,Q=geom(t.jd,t.ra,t.dec,t.dist,t.pa)
 age=epoch-q
 # Evaluate each grain's displacement relative to the parent under the same solar mass.
 # Elliptic f and g propagation with a different gravity and ejection speed for each grain.
 mu=SOLAR_MU*(1.-np.r_[0.,beta])
 vel=np.vstack([v,vel]);rv=vel@r;d=np.linalg.norm(r)
 a=1./(2./d-(vel*vel).sum(axis=1)/mu)
 m=age*np.sqrt(mu/a**3);u=m.copy()
 for _ in range(10):
  h=rv/np.sqrt(mu*a)
  z=u-(1.-d/a)*np.sin(u)+h*(1.-np.cos(u))-m
  u-=z/(1.-(1.-d/a)*np.cos(u)+h*np.sin(u))
 assert max(abs(z))<1.e-12
 f=1.-a/d*(1.-np.cos(u));g=age-np.sqrt(a**3/mu)*(u-np.sin(u))
 grain=f[:,None]*r+g[:,None]*vel
 delta=grain[1:]-grain[0]
 rad=-np.cross(sky[0],sky[1])
 # Tangent plane, allowing for the change in distance down the dust trail.
 E,N=(delta@sky.T*206264.806/(dist-delta@rad)[:,None]).T
 x0=np.interp(.006,beta,E);y0=np.interp(.006,beta,N)
 angle=np.degrees(np.arctan2(x0,y0))%360.
 x,y=orient(E,N,angle)
 sd=law['sd']*np.maximum(0.,age)*86400.*206264.806/(dist*AU)*(beta/.006)**law['spread']
 rise=.25*(beta/.006)**.30
 inten=rise/(1.+(beta/.075)**5)
 # Flux per unit x. The derivative accounts for the slightly curved relation.
 br=inten/np.maximum(np.gradient(x,np.log(beta)),.1)
 shape=np.column_stack([x,y,br,sd,beta])
 out=dict(ang=angle,age=age,r6=np.hypot(x0,y0),x50=np.interp(.050,beta,x),x75=np.interp(.075,beta,x),monotone=(np.diff(x)>0.).all(),side=(angle-t.sun+180)%360-180)
 return out,shape
def blocks(s):
 if s>='2026':return 'active'
 if s<'2020-12-01':return 'early'
 if s<'2021-02-13':return 'east'
 if s<'2021-02-24':return 'turn'
 if s<'2021-04':return 'west'
 return 'out'
def forecast():
 z=[]
 for name in ['previous','active']:
  d=pd.read_csv('ztf/'+name+'.csv')
  if name=='active':d=d[d.night<='2026-08-31']
  for t in d.itertuples():
   out,sh=extent(t,previous=name=='previous')
   z.append(dict(tag=t.tag,night=t.night,block=blocks(t.night),pa=t.pa,sun=t.sun,**out))
 a=pd.DataFrame(z)
 a.to_csv('flipforecast.csv',index=False)
 print(a.groupby('block').agg({'monotone':'sum','tag':'size','night':'nunique','r6':'median','x50':'median','x75':'median','side':'median'}).round(2).to_string())
 return a
def light(x,w,tracks,t,fake=False):
 xp,yp,br,sd,beta=tracks.T
 v=np.interp(x,xp,yp)
 sig=np.interp(x,xp,sd)
 bright=np.interp(x,xp,br,left=0.,right=0.)
 if fake:
  # More extended wings and extra broadening compared with the estimated PSF.
  fw=np.hypot(1.05*t.fwhm,2.355*1.12*sig)
  bb=max(2.2,t.beta)
  h=.5*fw/np.sqrt(2.**(1./bb)-1.)
  core=np.exp(gammaln(bb-.5)-gammaln(bb-1.))/(np.sqrt(np.pi)*h)
  profile=core*(1.+((w-v)/h)**2)**(.5-bb)
 else:
  width=np.hypot(.50*t.fwhm,sig)
  profile=np.exp(-.5*((w-v)/width)**2)/(np.sqrt(2*np.pi)*width)
 return bright*profile*t.scale**2
def line(x,y,f,d,t,ap,a,tracks,mask=1.5,clip=4.8):
 A=np.deg2rad(a);c,s=np.cos(A),np.sin(A)
 w=max(11.,3.8*t.fwhm)
 u=c*x+s*y;v=-s*x+c*y
 i=(u>=edges[0])&(u<edges[-1])&(abs(v)<w)&(d>max(3.,mask*t.fwhm))&(abs(f)<clip)
 u,v,y=u[i],v[i],f[i]
 k=ap*light(u,v,tracks,t)
 rows=[]
 for lo,hi in zip(edges[:-1],edges[1:]):
  p=(u>=lo)&(u<hi)
  if p.sum()<16:continue
  # Require spatial coverage based on the geometry, independently of the expected signal strength.
  iz=u[p];iy=v[p];h=k[p]
  fw=np.hypot(.50*t.fwhm,np.interp(iz,tracks[:,0],tracks[:,3]))
  shift=np.interp(iz,tracks[:,0],tracks[:,1])
  cover=np.sum(np.exp(-((iy-shift)/fw)**2)/fw)*t.scale**2/np.sqrt(np.pi)/(hi-lo)
  if cover<.4:continue
  H=np.column_stack([np.ones(len(h)),(iz-lo)/(hi-lo),iy/w])
  Q=np.linalg.qr(H,mode='reduced')[0]
  z=h-Q@(Q.T@h)
  b=z@z
  if b<1.e-7 or (h@h)>4.*b:continue
  rows.append(dict(lo=lo,hi=hi,q=z@y[p],m=b,cover=cover,n=len(h)))
 return rows
def trial(t,controls=True,extras=False):
 block=blocks(t.night)
 prev=block!='active'
 p,tracks=extent(t,previous=prev)
 if p['age']<10 or not p['monotone']:return []
 z=source(t);rows=[]
 for l in loc(t,z,nstar=3 if controls else 0,far=105.*t.km):
  u,v,f,d,ap=crop(t,z,l,far=105.*t.km)
  ok=(u*u+v*v<113.**2)&(u*u+v*v>=edges[0]**2)&np.isfinite(f)
  u,v,f,d=[q[ok] for q in (u,v,f,d)]
  C=np.cos(np.deg2rad(p['side']));S=np.sin(np.deg2rad(p['side']))
  x,y=u*C+v*S,-u*S+v*C
  target=l[0]=='asteroid'
  rec=dict(tag=t.tag,night=t.night,block=block,source=l[0],filter=t.filtercode,age=p['age'],ap=ap,psf=t.fwhm)
  def append(label,theta=0.,flux=f,geom=tracks,**args):
   rows.extend({**rec,'test':label,'angle':theta,**r} for r in line(x,y,flux,d,t,ap,theta,geom,**args))
  for theta in ang if target else [0,-90,90,-180]:append('normal',theta)
  if target:
   append('sun',-p['side'])
   for phase in [-90.,90.,180.]:
    a=np.deg2rad(phase)
    add=ap*light(x*np.cos(a)+y*np.sin(a),-x*np.sin(a)+y*np.cos(a),tracks,t,True)
    for k in [.05,.20,1.]:append('add'+str(k),phase,flux=f+k*add)
   if extras:
    append('loose',mask=1.1,clip=5.8);append('tight',mask=2.,clip=3.8)
    for shift in [-30.,-12.,12.,30.]:
     par,new=extent(t,previous=prev,shift=shift)
     if par['age']>10 and par['monotone']:append('shift'+str(int(shift)),par['ang']-p['ang'],geom=new)
 return rows

def summarize(a,reps=4000):
 z=a.groupby(['tag','night'])[['q','m']].sum().reset_index()
 if not len(z):return {}
 q=z.q.to_numpy();m=z.m.to_numpy()
 # Robust weighted amplitude of the template. Work at the frame level.
 def fit(n):
  b=(q*n).sum(axis=-1)/np.maximum(1.e-30,(m*n).sum(axis=-1))
  for j in range(5):
   norm=(q-m*np.expand_dims(b,-1))/np.sqrt(m)
   w=n/np.maximum(1.,np.abs(norm)/3.)
   den=np.sqrt((m*w).sum(axis=-1))
   b=(q*w).sum(axis=-1)/np.maximum(1.e-30,den**2)
  return b,den,w
 b,den,w=fit(np.ones(len(z)))
 days,ind=np.unique(z.night,return_inverse=True)
 wt=np.bincount(ind,weights=m*w)
 N=len(days)
 r=np.random.default_rng(20201101)
 n=r.multinomial(N,np.ones(N)/N,size=reps)
 val=fit(n[:,ind])[0]
 lo,hi=np.percentile(val,[2.5,97.5])
 week=pd.to_datetime(z.night).dt.to_period('W').astype(str)
 _,idx=np.unique(week,return_inverse=True)
 J=len(np.unique(idx))
 lower,upper=np.percentile(fit(r.multinomial(J,np.ones(J)/J,size=reps)[:,idx])[0],[2.5,97.5])
 jack=fit(1.-np.eye(N)[:,ind])[0] if N>1 else np.array([np.nan])
 return dict(n=len(z),intervals=len(a),nights=N,eff=wt.sum()**2/np.sum(wt*wt),scale=b,error=1./den,S=b*den,lo=lo,hi=hi,wlo=lower,whi=upper,minskip=jack.min(),maxskip=jack.max(),median=(q/m).mean() if len(q)==1 else np.median(q/m),pos=(q>0).sum())
def result(v,name):
 blocks=[('pair',v[v.block.isin(['east','west'])])]+list(v.groupby('block'))
 rows=[]
 for block,b in blocks:
  if len(b)==0:continue
  for (test,source),z in b.groupby(['test',b.source=='asteroid']):
   groups=list(z.groupby('angle')) if test=='normal' or test.startswith('add') else [(0,z)]
   for theta,q in groups:
    rows.append(dict(block=block,source='target' if source else 'stars',test=test,theta=theta,**summarize(q)))
  select=b[(b.source=='asteroid')&(b.test=='normal')&(b.angle==0)]
  for f,h in list(select.groupby('filter'))+list(select.groupby('lo')):
   rows.append(dict(block=block,source='target',test='alt'+str(f),theta=0,**summarize(h)))
 out=pd.DataFrame(rows)
 out.to_csv(name+'all.csv',index=False)
 s=out[(out.source=='target')&(out.test=='normal')&(out.theta==0)].copy()
 s['better']=s.block.map(lambda k:out[(out.block==k)&(out.test=='normal')&(out.source=='target')&(abs(out.theta)>=20)].S.max())
 s.to_csv(name+'summary.csv',index=False)
 print(s[['block','n','nights','scale','error','S','lo','hi','wlo','whi','eff','better']].round(4).to_string(index=False),flush=True)
 a=out[out.test.str.startswith('add')]
 print(a.groupby(['block','test']).scale.agg(['min','median','max']).round(4).to_string(),flush=True)
 return out
def run(key):
 sets=['early','reserved'] if key=='active' else ['previous']
 d=pd.concat([pd.read_csv('ztf/work'+s+'.csv') for s in sets])
 rows=[]
 for t in d[d.usable].itertuples():
  rows.extend(trial(t,extras=True))
  if t.Index%10==0:print(t.tag,flush=True)
 q=pd.DataFrame(rows)
 name='flip'+key
 q.to_csv(name+'raw.csv.gz',index=False)
 result(q,name)
if __name__=='__main__':
 for key in sys.argv[1:]:
  if key=='forecast':forecast()
  else:run(key)
