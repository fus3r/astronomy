"""Translate a 2026 dust impulse to a previous revolution at the same orbital phase."""
from state import *
from dust import SOLAR_MU,AU,propagate
from lcodynamics import geom
from scipy.optimize import brentq
def anomaly(t):
 x=orbit(t);v=orbit(t,1)
 h=np.cross(x,v);e=np.cross(v,h)/SOLAR_MU-unit(x)
 return np.rad2deg(np.arctan2(np.sum(np.cross(e,x)*unit(h),axis=-1),np.sum(x*e,axis=-1)))
def when(t,a='2020-09-01',b='2021-01-31'):
 return brentq(lambda z:anomaly(z)-anomaly(t),Time(a,scale='tdb').jd,Time(b,scale='tdb').jd)
law=dict(vn=-.0203,power=1.1326,sd=.1338,spread=.1469,epoch='2026-05-03T07:14:00')
def launch(epoch='2026-05-03T07:14:00',prev=True):
 t=Time(epoch,scale='tdb').jd
 return when(t) if prev else t
def one(t,b=.006,ref=law,prev=True):
 start=launch(ref['epoch'],prev)
 epoch,sky,dist,q=geom(t.jd,t.ra,t.dec,t.dist,t.pa)
 r=orbit(start);v=orbit(start,1)
 n=unit(np.cross(r,v))
 vel=np.array([v,v+n*ref['vn']*(b/.006)**ref['power']*86400/AU,v])
 days=np.full(3,epoch-start)
 rv=propagate(r[None,:].repeat(3,axis=0),vel,days,np.array([b,0.]),0.)
 offset=(rv[:2,0]-rv[2,1])@sky.T*206264.806/dist
 pa=(np.rad2deg(np.arctan2(*offset.T)))%360.
 width=ref['sd']*(b/.006)**ref['spread']*days[0]*86400*206264.806/(dist*AU)
 return dict(tag=t.tag,night=t.night,nu=(t.nu+180)%360-180,sun=t.sun,vpa=t.pa,age=days[0],hyp=pa[1],zero=pa[0],length=np.linalg.norm(offset[1]),sd=width)
def allages():
 for dt in ['2026-03-28','2026-04-28','2026-05-03T07:14:00','2026-06-02']:
  jt=launch(dt)
  print(dt,round(anomaly(jt),4),Time(jt,format='jd',scale='tdb').iso)
 x=pd.read_csv("ztf/previous.csv")
 z=pd.DataFrame([one(t) for t in x.itertuples()])
 z.to_csv('returndirections.csv',index=False)
 print(z[z.age>10].groupby(z.night.str[:7])[['nu','sun','vpa','age','hyp','zero','length','sd']].median().round(2).to_string())
 print('check',abs(anomaly(x.jd)-z.nu).max())
if __name__=='__main__':allages()
