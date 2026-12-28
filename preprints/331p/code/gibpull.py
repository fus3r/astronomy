"""Release dates with the gravity of the primary included. A fragment starts at the surface, moves straight out and slows down.
Same positions, errors and orbit as gibpredict.py. The other fragments are ignored. usage: gibpull.py DENSITY..."""
import warnings;warnings.filterwarnings('ignore')
from gibpredict import *
from gibgeo import gravity,basis
from scipy.integrate import solve_ivp
R0=.80;GK=6.67430e-20*86400.**2;T00=2457200.     # km, km^3/kg/day^2
_c={}
def setup():
    if not _c:F,vis,T=tracks();_c.update(F=F,T=T,tide=gravity(F.g.body))
    return _c
def fly(t,v,mu):
    """State at T00 (km, km/day) for a release at time t with speed v (cm/s, after escape) in the radial, transverse, normal frame."""
    c=setup();b=basis(c['F'].g.body,np.array([t]))[0];w=b@(np.asarray(v)*.864);s=np.linalg.norm(w);u=w/s;y=np.r_[u*R0,u*np.sqrt(s*s+2*mu/R0)];T=c['tide']
    def f(x,y):r=y[:3];return np.r_[y[3:],T(x)@r-mu*r/np.dot(r,r)**1.5]
    q=solve_ivp(f,(t,T00),y,method='DOP853',rtol=1e-9,atol=1e-9,max_step=30.);return q.y[:,-1]
def one(job):
    k,t,mu,sig=job;c=setup();F=c['F'];o=c['T'][k];ix=[F.V.index(v) for v in o];y=np.concatenate([o[F.V[i]] for i in ix]);H=F.geo['plane'][ix].reshape(-1,6) if F.geo['plane'].shape[-1]==6 else None
    j=int(np.argmin(abs(F.T-t)));A=F.M[j][ix].reshape(-1,3)/sig;v=np.linalg.solve(A.T@A+np.eye(3)/400,A.T@(y/sig))
    m=lambda v:H@fly(t,v,mu)
    for it in range(5):
        p=m(v);J=np.column_stack([(m(v+d)-p)/.05 for d in np.eye(3)*.05]);r=(y-p)/sig;W=J/sig;dv=np.linalg.solve(W.T@W+np.eye(3)*1e-8,W.T@r);n=np.linalg.norm(dv);v=v+dv*min(1.,3./max(n,1e-9))
        if n<2e-3:break
    r=(y-m(v))/sig;return dict(k=k,t=t,mu=mu,chi2=float(r@r),v0=v[0],v1=v[1],v2=v[2],it=it)
if __name__=="__main__":
    D=[float(x) for x in sys.argv[1:]] or [0.,1600.];span={'A':('2011-05-15','2011-08-01',3.),'F1':('2011-03-15','2011-10-15',9.),'F2':('2011-05-15','2011-08-01',3.),'F3':('2011-04-15','2011-11-15',9.),'F5':('2011-05-15','2011-08-01',3.),'F4':('2012-03-01','2012-06-15',4.)};jobs=[]
    for rho in D:
        mu=GK*rho*1e9*4/3*np.pi*.771**3
        for k,(a,b,h) in span.items():jobs+=[(k,t,max(mu,1e-9),SIG0) for t in np.arange(day(a),day(b),h)]
    setup()
    with ProcessPoolExecutor(6) as ex:q=pd.DataFrame(ex.map(one,jobs,chunksize=2))
    q['rho']=np.round(q.mu/(GK*1e9*4/3*np.pi*.771**3));q.to_csv(root/'pull.csv',index=False);fine=np.arange(day('2011-04-01'),day('2011-11-01'),.25)
    for rho,z in q.groupby('rho'):
        print('\ndensity',rho);cur={}
        for k,g in z.groupby('k'):
            g=g.sort_values('t');c=CubicSpline(g.t,g.chi2);x=np.arange(g.t.min(),g.t.max(),.25);y=c(x);i=int(np.argmin(y));ok=x[y<y[i]+3.84];s=x[y<y[i]+1];b=g.iloc[int(np.argmin(g.chi2))];print(k,'chi2',round(y[i],1),'release',iso(x[i]),'68%',iso(s.min()),iso(s.max()),'95%',iso(ok.min()),iso(ok.max()),'speed after escape',round(np.linalg.norm([b.v0,b.v1,b.v2]),1));cur[k]=(c,g.t.min(),g.t.max(),y[i])
        for S in (['A','F2','F5'],['A','F1','F2','F3','F5']):
            lo=max(cur[k][1] for k in S);hi=min(cur[k][2] for k in S);x=np.arange(lo,hi,.25);y=sum(cur[k][0](x) for k in S);i=int(np.argmin(y));ok=x[y<y[i]+3.84];print('one date for',S,iso(x[i]),'95%',iso(ok.min()),iso(ok.max()),'extra chi2',round(y[i]-sum(cur[k][3] for k in S),1),'for',len(S)-1,'fewer dates')
