"""If the bodies left together, how heavy is 331P? The primary's gravity delays slow bodies more than fast ones.
Every body keeps its own velocity. They share one release date and one density (sphere of radius 771 m). usage: gibmass.py"""
from gibpull import *
from scipy.interpolate import RectBivariateSpline
import gibpull,itertools
from gibmore import *
RHO=[1.,150,300,450,600,800,1000,1300,1600,2000]
def obs_more():
    """Positions of O and H=Q: peaks within 0.1 arcsec of the refined track, signal above 2.5."""
    q=table();R=pd.read_csv(root/'deep-members.csv').set_index('name');F,O=load_obs();o={}
    for k in ('O','H=Q'):
        b=R.loc[k];P=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(day(b.release)))@b[['vr','vt','vn']].to_numpy(float);d={}
        for v in V9:
            x=P[F.V.index(v)];f=dict(np.load(root/f'seek-{v}.npz'));z,ds,dp=at(v,*x,r=.10);u=f['u']
            if z>2.5:
                s=x@u+ds;p=-x[0]*u[1]+x[1]*u[0]+dp;d[v]=np.array([s*u[0]-p*u[1],s*u[1]+p*u[0]])
        o[k]=(d,.02);print(k,list(d),flush=True)
    return F,O|o
def fitone(job):
    k,ob,sig,t,mu=job;c=gibpull.setup();F=c["F"];ix=[F.V.index(v) for v in ob];y=np.concatenate([ob[F.V[i]] for i in ix]);H=F.geo['plane'][ix].reshape(-1,6);j=int(np.argmin(abs(F.T-t)));A=F.M[j][ix].reshape(-1,3)/sig;v=np.linalg.solve(A.T@A+np.eye(3)/400,A.T@(y/sig));m=lambda v:H@gibpull.fly(t,v,mu)
    for it in range(6):
        p=m(v);J=np.column_stack([(m(v+d)-p)/.05 for d in np.eye(3)*.05]);r=(y-p)/sig;W=J/sig;dv=np.linalg.solve(W.T@W+np.eye(3)*1e-8,W.T@r);n=np.linalg.norm(dv);v=v+dv*min(1.,3./max(n,1e-9))
        if n<2e-3:break
    r=(y-m(v))/sig;B=basis(F.g.body,np.array([t]))[0];return dict(k=k,t=t,mu=mu,chi2=float(r@r),vr=v[0],vt=v[1],vn=v[2],x=(v@B)[0],y=(v@B)[1],z=(v@B)[2])
if __name__=="__main__":
    F,O=obs_more();O.pop('B');O.pop('F4');J=[];TT=np.arange(day('2011-05-20'),day('2011-07-31'),4.)
    for rho in RHO:
        for k,(ob,sig) in O.items():J+=[(k,ob,sig,t,GK*rho*1e9*4/3*np.pi*.771**3) for t in TT]
    with ProcessPoolExecutor(7) as ex:r=pd.DataFrame(ex.map(fitone,J,chunksize=6))
    r['rho']=np.round(r.mu/(GK*1e9*4/3*np.pi*.771**3));r.to_csv(root/'mass.csv',index=False)
