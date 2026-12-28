"""Repeat the joint fit of mass and date with sunlight included for each body by its published size. Adds to gibbs/sun.json.
usage: gibsunmass.py THERMAL   (0, 0.1 or -0.1: force along the orbit as a share of the radial one)"""
from gibextra import *
from scipy.interpolate import CubicSpline as CS
AU=149597870.7;GMS=1.32712440018e11*86400.**2
RADIUS=dict(A=.110,F1=.057,F2=.056,F3=.060,F5=.040,F6=.062,O=.055)   # km, published for an albedo of 0.05
_s={}
def sunfly(t,v,mu):
    c=gibpull.setup();F=c['F'];b=basis(F.g.body,np.array([t]))[0];w=b@(np.asarray(v)*.864);s=np.linalg.norm(w);u=w/s;y=np.r_[u*gibpull.R0,u*np.sqrt(s*s+2*mu/gibpull.R0)];T=c['tide']
    if 'a' not in _s:
        x=np.arange(2455650.,2457215.,5.);r=F.g.body(x);d=np.linalg.norm(r,axis=1)*AU;B=basis(F.g.body,x);_s['a']=CS(x,(GMS/d**2)[:,None]*B[:,:,0]);_s['b']=CS(x,(GMS/d**2)[:,None]*B[:,:,1])
    k=_s['beta'];th=_s['th'];A=_s['a'];C=_s['b']
    def f(x,y):r=y[:3];return np.r_[y[3:],T(x)@r-mu*r/np.dot(r,r)**1.5+k*(A(x)+th*C(x))]
    return gibpull.solve_ivp(f,(t,gibpull.T00),y,method='DOP853',rtol=1e-9,atol=1e-9,max_step=30.).y[:,-1]
def one(job):
    k,ob,sg,t,mu,H,beta,th=job;_s['beta']=beta;_s['th']=th;gibpull.fly=sunfly;return dict(fitjob((k,ob,sg,t,mu,H)),beta=beta)
if __name__=="__main__":
    th=float(sys.argv[1]);F,D=positions();fin=json.load(open(root/'final.json'));T=np.arange(fin['all seven']['t']-4,fin['all seven']['t']+4.1,2.);R=[1.,150.,280.,400.,550.,800.];J=[]
    for k in MAIN:
        ob={v:x for v,(x,s) in D[k].items()};sg={v:err(s) for v,(x,s) in D[k].items()};z=fin['body '+k]
        for rho in R:
            for t in T:J.append((k,ob,sg,t,GK*rho*1e9*V,[t,day(OWN.get(k,'2011-06-19'))],5.7e-4/(1600*RADIUS[k]*1000),th))
    with ProcessPoolExecutor(3) as ex:r=pd.DataFrame(ex.map(one,J,chunksize=3))
    r['rho']=np.round(r.mu/(GK*1e9*V));from scipy.interpolate import RectBivariateSpline as RS
    x=np.arange(1.,800.);tt=np.arange(T[0],T[-1],.05);C={k:RS(np.array(R),T,g.pivot(index='rho',columns='t',values='chi2').to_numpy(),kx=3,ky=3)(x,tt) for k,g in r.groupby('k')};out={}
    for lab,S in (('all seven',MAIN),('all but O',[k for k in MAIN if k!='O'])):
        c=sum(C[k] for k in S);m=c.min(1);i=int(np.argmin(m));ok=x[m<m[i]+3.84*INF**2];out[lab]=dict(mass=x[i]*V*1e9/1e11,lo=ok.min()*V*1e9/1e11,hi=ok.max()*V*1e9/1e11,t=iso(tt[int(np.argmin(c[i]))]),chi2=float(m[i]),zero=float((m[0]-m[i])/INF**2));print('thermal',th,lab,{a:(round(b,2) if isinstance(b,float) else b) for a,b in out[lab].items()})
    json.dump(out,open(root/f'sunmass{th:g}.json','w'),default=float)
