"""Final orbits with all eleven visits: one date and one mass for the main group, own dates for the rest, launch plane and pole.
Positions: the stronger bodies are peaks near their tracks. usage: gibsolve.py"""
from gibmass3 import *
from gibfinal import V11
from scipy.stats import chi2 as X2
MAIN=['A','F1','F2','F3','F5','F6','O']
def positions():
    F,O=load_obs();gib=dict(gibpredict.tracks()[2]);R=pd.read_csv(root/'deep-members.csv').set_index('name');P6=pd.concat([pd.read_csv(root/'track-predictions.csv'),pd.read_csv(root/'track-predictions-6.csv')]);out={}
    for k in ('A','B','C','F1','F2','F3','F4','F5','F6','O','H=Q'):
        if k in ('O','H=Q'):b=R.loc[k];P=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(day(b.release)))@b[['vr','vt','vn']].to_numpy(float);pred=lambda v:P[F.V.index(v)]
        elif k=='C':pred=lambda v:(gib['C'][v] if v in gib['C'] else P6[(P6.fragment=='C')&(P6.visit==v)][['e','n']].to_numpy()[0])
        else:pred=lambda v,k=k:(P6[(P6.fragment==k)&(P6.visit==v)][['e','n']].to_numpy()[0] if v!='icxa01' and v!='idaq01' and v!='idaq02' else O[k][0].get(v))
        d={}
        for v in V11:
            x=pred(v)
            if x is None:continue
            f=np.load(root/f'seek-{v}.npz');z=f['z'];u=f['u'];s=x@u;p=-x[0]*u[1]+x[1]*u[0];i=int(round((s-float(f['s0']))/SC));j=int(round((p+HALF)/SC));w=4
            if j-w<0 or i-w<0 or j+w+1>z.shape[0] or i+w+1>z.shape[1]:continue
            c=np.nan_to_num(z[j-w:j+w+1,i-w:i+w+1],nan=-9);a,b2=np.unravel_index(np.argmax(c),c.shape);sn=c[a,b2]
            if sn<3.3 or a in (0,2*w) or b2 in (0,2*w):continue
            jj,ii=fine(z,np.array([j-w+a]),np.array([i-w+b2]));S=float(f['s0'])+SC*ii[0];Q=-HALF+SC*jj[0];d[v]=(np.array([S*u[0]-Q*u[1],S*u[1]+Q*u[0]]),float(sn))
        out[k]=d
    return F,out
def err(sn):return float(np.hypot(.010,.055/sn))
def fitjob(job):
    k,ob,sg,t,mu,starts=job;c=gibpull.setup();F=c['F'];ix=[F.V.index(v) for v in ob];w=np.repeat([sg[v] for v in ob],2);y=np.concatenate([ob[F.V[i]] for i in ix])/w;H=F.geo['plane'][ix].reshape(-1,6)/w[:,None];b=None;S=[]
    for s in starts:
        j=int(np.argmin(abs(F.T-s)));A=F.M[j][ix].reshape(-1,3)/w[:,None];S.append(np.linalg.solve(A.T@A+np.eye(3)/400,A.T@y))
    f=lambda v:H@gibpull.fly(t,v,mu)-y
    for v0 in S:
        if np.linalg.norm(v0)<.3:v0=v0*.3/max(np.linalg.norm(v0),1e-6)
        r=least_squares(f,v0,x_scale=[1.,.1,.3],diff_step=1e-3,xtol=1e-7,ftol=1e-6,gtol=1e-7,max_nfev=40)
        if b is None or 2*r.cost<b[0]:b=(2*r.cost,r.x,r.jac)
    v=b[1];B=basis(F.g.body,np.array([t]))[0];C=np.linalg.inv(b[2].T@b[2]);return dict(k=k,t=t,mu=mu,chi2=b[0],vr=v[0],vt=v[1],vn=v[2],x=(v@B)[0],y=(v@B)[1],z=(v@B)[2],**{f'c{i}{j}':(B.T@C@B)[i,j] for i in range(3) for j in range(i,3)})
OWN={'O':'2011-05-16','H=Q':'2011-07-25','F1':'2011-06-07','F3':'2011-08-01','A':'2011-06-15','F4':'2012-03-30','B':'2011-04-29','C':'2011-07-08'}
if __name__=="__main__":
    F,D=positions();rows=[dict(body=k,visit=v,e=x[0],n=x[1],signal=s,error=err(s)) for k,d in D.items() for v,(x,s) in d.items()];pd.DataFrame(rows).to_csv(root/'final-positions.csv',index=False);print({k:len(d) for k,d in D.items()});V=4/3*np.pi*.771**3;TT=np.arange(day('2011-06-17'),day('2011-06-26'),1.);R=[1.,120,220,320,420,550,800,1200,1600];J=[]
    for rho in R:
        for k in MAIN:ob={v:x for v,(x,s) in D[k].items()};sg={v:err(s) for v,(x,s) in D[k].items()};J+=[(k,ob,sg,t,GK*rho*1e9*V,[t,day(OWN.get(k,'2011-06-19'))]) for t in TT]
    with ProcessPoolExecutor(7) as ex:r=pd.DataFrame(ex.map(fitjob,J,chunksize=4))
    r['rho']=np.round(r.mu/(GK*1e9*V));r.to_csv(root/'final-mass.csv',index=False)
