"""Candidate sidereal rotation fits. Phase-angle-bisector approximation with HG phase law."""
from rotation import *
import sys
JD0=2458700
def tri(j,b,t,f,pole):
 L,B=np.radians(pole)
 x=np.array([-np.sin(L),np.cos(L),0.])
 k=np.array([np.cos(B)*np.cos(L),np.cos(B)*np.sin(L),np.sin(B)])
 y=np.cross(k,x)
 return x,y,k
def rate(p):return 24/3.897+p[0]/4000
def get_z(v,po):
 x,y,z=tri(None,None,None,None,po)
 a,b,c=(v@np.column_stack([x,y,z])).T
 return a,b,c
def projection(t,v,p):
 a,b,c=get_z(v,p[2:4]);w=2*np.pi*(rate(p)*(t-JD0)+p[1])
 return a*np.cos(w)+b*np.sin(w),-a*np.sin(w)+b*np.cos(w),c
def ell(t,v,alpha,p):
 x,y,z=projection(t,v,p)
 scale=(1+np.exp(-2*p[4]))*.5
 light=x*x*np.exp(-2*p[4])+y*y+z*z*np.exp(2*p[5])
 return -1.25*np.log10(light/scale)
def inputs(d):
 t=d.t.to_numpy();v=d[['x','y','z']].to_numpy();phi=d.alpha.to_numpy();m=d.H.to_numpy();err=np.hypot(d.sig,np.where(d.band=='G',.02,.036)).to_numpy()
 f=np.select([d.band=='G',d.band=='g',d.band=='r'],[0,1,2],default=2)
 return t,v,phi,m,err,f
def residual(p,t,v,phi,m,err,f):
 zm=ell(t,v,phi,p)+phase(phi,p[6])-phase(phi)+p[7:10][f]
 return zm-m
def raw(p,*args):return residual(p,*args)/args[4]
def fit(init,args,sense):
 lo=np.array([-14,-2.,-400,0.1 if sense>0 else -89.99,.005,.0,-.045,11.5,12,11.5])
 hi=np.array([14,2.,760,89.99 if sense>0 else -.1,.9,.7,.6,13.2,13.5,13.])
 result=least_squares(raw,np.clip(init,lo+1e-6,hi-1e-6),bounds=(lo,hi),args=args,loss='soft_l1',f_scale=1.55,ftol=1.e-9,xtol=1.e-9,max_nfev=120,x_scale=[.2,.1,80,40,.25,.1,.15,.1,.1,.1])
 p=result.x
 return p,result.cost
def init_phase(P,L,B,args):
 t,v,phi,m,err,f=args
 a,b,c=get_z(v,[L,B])
 w=2*np.pi*(24/P*(t-JD0))-np.arctan2(b,a)
 A=np.column_stack([(1-c*c)*np.cos(2*w),(1-c*c)*np.sin(2*w),np.eye(3)[f]])
 u=np.linalg.lstsq(A/err[:,None],m/err,rcond=None)[0]
 ang=np.arctan2(-u[1],u[0])/(4*np.pi)
 return np.r_[(24/P-24/3.897)*4000,ang,L,B,.26,.1,.22,u[2:5]]
def record_fit(p,c,args,label):
 r=residual(p,*args)
 return dict(P=24/rate(p),L=p[2]%360,B=p[3],phi=p[1]%1,ba=np.exp(-p[4]),ca=np.exp(-p[4]-p[5]),G=p[6],Hgg=p[7],Hg=p[8],Hr=p[9],cost=c,med=np.median(abs(r)),rms=np.mean(r**2)**.5,origin=label,**{f'p{i}':a for i,a in enumerate(p)})
def read():
 c=pd.read_csv("photometry.csv",dtype={'candid':str,'year':str})
 g=pd.read_csv('gaiaobs.csv',dtype={'transit_id':str})
 omit=g.groupby('transit_id').obs_rejected_by_fit.mean()
 om=omit[omit>.7].index
 return select(c[~c.candid.isin(om)])
def run(d,name,broad=True):
 args=inputs(d);records=[]
 for sign,p0 in [(-1,[3.896995,3.896683,3.897398,3.897893,3.896111]),(1,[3.896375,3.897085,3.896683,3.897398,3.896192,3.897250])]:
  for P in p0 if broad else p0[:1]:
   for L in np.arange(0,360,45 if broad else 90):
    for B in ([25.,68.] if broad else [55.]):
     z=init_phase(P,L,B*sign,args)
     p,c=fit(z,args,sign)
     records.append(record_fit(p,c,args,f'{P}-{L}-{B*sign}'))
   print(name,P,sign,round(min(r['cost'] for r in records if r['B']*sign>0),2),flush=True)
 r=pd.DataFrame(records).sort_values('cost');r.to_csv(name+'.csv',index=False)
 print(r.loc[~r[['P','L','B']].round({'P':5,'L':-1,'B':-1}).duplicated(),:'origin'].head(10).round(6).to_string(index=False))
 return r
def unpack(r):
 return r[[f'p{i}' for i in range(10)]].to_numpy(float)
if __name__=='__main__':
 d=read()
 print(d.groupby('band').H.count())
 r=run(d[d.year<'2026'],'ellpre')

