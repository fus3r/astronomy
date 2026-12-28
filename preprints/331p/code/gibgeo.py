"""Differential astrometry of 331P from the 2015–18 measurements.
Propagate linearized relative states using the gravitational tidal tensor
along the JPL orbit of the primary. Observer at the geocenter.
"""
from gibstate import *
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks
# km, day, radian unless noted otherwise
AU=149597870.70
DAY=86400.
SEC=180.*3600./np.pi
C=299792.458*DAY/AU
gm={'sun':1.32712440041279419e11,'mercury':22031.868551,
    'venus':324858.592,'earth':398600.435507+4902.800118,'mars':42828.375816,
    'jupiter':126712764.1,'saturn':37940584.8418,'uranus':5794556.4,'neptune':6836527.10058}
def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)
def basis(orbit,t):
    v=orbit(t,1)
    r=unit(orbit(t))
    n=unit(np.cross(r,v))
    return np.stack([r,np.cross(n,r),n],axis=-1)
def gravity(orbit,by='all',step=.75):
    ts=np.arange(2454833.,2461515.,step)
    r=orbit(ts)
    def field(name,d):
        f=np.linalg.norm(d,axis=1)
        h=3.*d[:,:,None]*d[:,None,:]/f[:,None,None]**2-np.eye(3)
        return gm[name]*(DAY**2/AU**3)*h/f[:,None,None]**3
    h=field('sun',r)
    for k in (bodies if by=='all' else ['jupiter','saturn'] if by=='major' else []):
        assert (root/f'{k}-vectors.csv.gz').exists(),k
        p=ephemeris(k)
        h+=field(k,r-p(ts))
    return CubicSpline(ts,h,extrapolate=False)
def states(T,rtol=2.e-12):
    def f(t,s):
        rr=s.reshape(6,6)
        return np.vstack([rr[3:],T(t)@rr[:3]]).ravel()
    t0=2457200.
    def span(t1):
        p=solve_ivp(f,(t0,t1),np.eye(6).ravel(),method='DOP853',rtol=rtol,atol=rtol*1.e-3,max_step=12.,dense_output=True)
        assert p.success
        return p.sol
    before=span(2454835.);after=span(2461475.)
    def phi(t):
        t=np.asarray(t)
        x=np.atleast_1d(t).ravel();assert min(x)>=2454835. and max(x)<=2461475.
        v=np.empty((len(x),6,6));old=x<t0
        if old.any():v[old]=before(x[old]).T.reshape(-1,6,6)
        if (~old).any():v[~old]=after(x[~old]).T.reshape(-1,6,6)
        return v.reshape(t.shape+(6,6))
    return phi
class Geometry:
    def __init__(self,by='all',step=.75):
        self.body=ephemeris()
        self.earth=ephemeris('earth')
        self.phi=states(gravity(self.body,by,step))
    def observer(self,jd):
        t=Time(np.asarray(jd),format='jd',scale='utc').tdb.jd
        pos=self.earth(t)
        te=t
        for _ in range(5):
            x=self.body(te)
            s=x-pos
            dist=np.linalg.norm(s,axis=1)
            te=t-dist/C
        v=unit(s)
        ra=np.arctan2(v[:,1],v[:,0]);dec=np.arcsin(v[:,2])
        east=unit(np.cross([0.,0.,1.],v))
        north=np.cross(v,east)
        speed=self.body(te,1)
        retard=np.eye(3)-speed[:,:,None]*v[:,None,:]/(C+np.sum(v*speed,axis=1))[:,None,None]
        plane=(np.stack([east,north],axis=1)@retard)*(SEC/AU/dist)[:,None,None]
        return dict(emit=te,dist=dist,plane=plane@self.phi(te)[:,:3],
                    ra=np.degrees(ra)%360.,dec=np.degrees(dec))
    def initial(self,tdb):
        # One cm/s becomes 0.864 km/day at the release epoch.
        b=basis(self.body,tdb)*.864
        return np.linalg.solve(self.phi(tdb),np.concatenate([np.zeros_like(b),b],axis=-2))
    def offset(self,geo,t,v):
        return geo['plane']@(self.initial(t)@np.array(v))
def later():
    z=pd.read_csv(root/'later.csv')
    z=z[(z.dataRights=='PUBLIC')&(z.target_name=='331P')].sort_values('t_min').copy()
    assert len(z)==42
    z['jd']=2400000.5+(z.t_min+z.t_max)/2.
    z['group']=(z.jd.diff()>.04).cumsum()
    return z
def obs(k,bl='P'):
    x=pd.read_csv(root/'hui.csv')
    d=x.dropna(subset=[k+'ra',bl+'ra']).reset_index(drop=True)
    u=SEC*np.deg2rad(d[k+'ra']-d[bl+'ra'])*np.cos(np.deg2rad(.5*(d[bl+'dec']+d[k+'dec'])))
    v=3600.*(d[k+'dec']-d[bl+'dec'])
    return d,np.column_stack([u,v])
def day(s):
    return Time(s,format='isot',scale='tdb').jd
def iso(t):
    return Time(t,format='jd',scale='tdb').isot[:10]
published={'AP':('2011-06-15',.62,[-5.398,6.39473,-1.3693]),'BP':('2011-04-26',0.,[.04,1.1767,-.064]),'BA':('2011-06-12',.15,[5.939,-5.2422,1.309]),
           'CB1':('2011-12-10',0.,[-.723,.2715,-.001]),'CB2':('2013-12-23',0.,[.724,.1661,-.024])}
def forecast(g):
    p=later();future=p.groupby('visit').jd.mean()
    new=g.observer(future)
    o=[]
    for label,(s,h,v) in published.items():
        d,m=obs(*label[:2])
        ex=g.observer(d.jd);t=day(s)+h
        q=g.offset(ex,t,v)
        r=m-q
        a=g.offset(new,t,v)
        for i,k in enumerate(future.index):
            o.append(dict(label=label,visit=k,groups=len(d),tdb=t,vr=v[0],vt=v[1],vn=v[2],rms=np.mean(r*r)**.5,
                          e=a[i,0],n=a[i,1],sep=np.linalg.norm(a[i])))
        print(label,'old',m[0].round(4),q[0].round(4),'rms',np.mean(r*r)**.5,'mean',r.mean(axis=0).round(4))
        print('new',a.round(4))
    return pd.DataFrame(o)
if __name__=="__main__":
    by=sys.argv[1] if len(sys.argv)>1 else 'all'
    g=Geometry(by)
    q=forecast(g);q.to_csv(root/f'table4-{by}.csv',index=False)
    print(q[['label','visit','e','n','sep']].round(3).to_string(index=False))
