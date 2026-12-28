"""Mass of 331P from the lag of slow bodies, with a fitter that is checked for convergence (several starts, least squares to tolerance).
Replaces the numbers of gibmass.py, whose fixed six steps did not always converge. usage: gibmass2.py"""
from gibmass import *
from scipy.optimize import least_squares
def robust(job):
    k,ob,sig,t,mu,starts=job;c=gibpull.setup();F=c['F'];ix=[F.V.index(v) for v in ob];y=np.concatenate([ob[F.V[i]] for i in ix])/sig;H=F.geo['plane'][ix].reshape(-1,6)/sig;b=None;f=lambda v:H@gibpull.fly(t,v,mu)-y;S=[]
    for s in starts:
        j=int(np.argmin(abs(F.T-s)));A=F.M[j][ix].reshape(-1,3)/sig;S.append(np.linalg.solve(A.T@A+np.eye(3)/400,A.T@y))
    for v0 in S:
        if np.linalg.norm(v0)<.3:v0=v0*.3/max(np.linalg.norm(v0),1e-6)
        r=least_squares(f,v0,x_scale=[1.,.1,.3],diff_step=1e-3,xtol=1e-7,ftol=1e-6,gtol=1e-7,max_nfev=40)
        if b is None or 2*r.cost<b[0]:b=(2*r.cost,r.x)
    v=b[1];B=basis(F.g.body,np.array([t]))[0];return dict(k=k,t=t,mu=mu,chi2=b[0],vr=v[0],vt=v[1],vn=v[2],x=(v@B)[0],y=(v@B)[1],z=(v@B)[2])
def surface(r,rho,T):
    C={}
    for k,z in r.groupby('k'):
        p=z.pivot(index='rho',columns='t',values='chi2').sort_index();C[k]=RectBivariateSpline(np.sqrt(p.index.to_numpy()),p.columns.to_numpy(),np.sqrt(p.to_numpy()+1e-3),kx=3,ky=3)(np.sqrt(rho),T)**2
    return C
def report(lab,c,rho,T):
    V=4/3*np.pi*771.**3/1e11;m=c.min(1);i=int(np.argmin(m));a=rho[m<m[i]+1];b=rho[m<m[i]+3.84];print(f'{lab:34s} density {rho[i]:5.0f} ({a.min():.0f}-{a.max():.0f}; 95% {b.min():.0f}-{b.max():.0f}) mass {rho[i]*V:4.1f} ({b.min()*V:.1f}-{b.max()*V:.1f}) e11 kg, {iso(T[int(np.argmin(c[i]))])}, chi2 {m[i]:.1f}, zero mass +{m[0]-m[i]:.0f}, 1600 +{np.interp(1600,rho,m)-m[i]:.0f}')
if __name__=="__main__":
    F,O=obs_more();own={'O':'2011-05-16','H=Q':'2011-07-25','F1':'2011-06-07','F3':'2011-08-01','A':'2011-06-15'};cut={'O all':lambda v:True,'O no 2015':lambda v:not v.startswith('icxa'),'O no 2017':lambda v:not v.startswith('idaq'),'O no 2018':lambda v:not v.startswith('idnt')};S={k:O[k] for k in ('A','F1','F2','F3','F5','F6')}|{k:({v:x for v,x in O['O'][0].items() if f(v)},.02) for k,f in cut.items()};TT=np.arange(day('2011-06-16'),day('2011-06-29'),1.);R=[1.,100,200,300,400,550,800,1200,1600];J=[]
    for rho in R:
        for k,(ob,sig) in S.items():J+=[(k,ob,sig,t,GK*rho*1e9*4/3*np.pi*.771**3,[t,day(own.get(k.split()[0],'2011-06-19'))]) for t in TT]
    with ProcessPoolExecutor(7) as ex:r=pd.DataFrame(ex.map(robust,J,chunksize=4))
    r['rho']=np.round(r.mu/(GK*1e9*4/3*np.pi*.771**3));r.to_csv(root/'mass3.csv',index=False);rho=np.linspace(1,1600,800);T=np.arange(TT[0],TT[-1],.125);C=surface(r,rho,T);fast=C['F2']+C['F5']+C['F6']
    report('fast three alone',fast,rho,T)
    for k in ('A','F1','F3','O all','O no 2015','O no 2017','O no 2018'):report(k,fast+C[k],rho,T)
    report('A, F1, O',fast+C['A']+C['F1']+C['O all'],rho,T);report('A, F1, F3, O',fast+C['A']+C['F1']+C['F3']+C['O all'],rho,T)
