"""Numbers for the paper: launch dates that appear when gravity is ignored, the curves expected for a given mass,
the cost of one date, and a forecast for 2027. Writes gibbs/extra.json. usage: gibextra.py"""
from gibread import *
N0=np.array([.2926,.0339,-1.])          # launch plane at the reference date, in radial, transverse, normal axes
INF=1.71**.5                               # errors scaled so that the final fit has chi-square per degree of freedom of one
V=4/3*np.pi*.771**3
def scan(job):
    k,ob,sg,mu,lo,hi,st=job;g=np.arange(lo,hi,st);c=np.array([fitjob((k,ob,sg,t,mu,[t,day(OWN.get(k,'2011-06-19'))]))['chi2'] for t in g]);f=CubicSpline(g,np.sqrt(c));x=np.arange(g[0],g[-1],.05);y=f(x)**2;i=int(np.argmin(y));a=x[y<y[i]+INF**2];return dict(k=k,mu=mu,t=float(x[i]),lo=float(a.min()),hi=float(a.max()),chi2=float(y[i]))
def curve(job):
    """Launch on 20 June 2011 with speed s along direction q in the plane, seen at the eleven visits, fitted without gravity."""
    s,q,mu,t0=job;c=gibpull.setup();F=c['F'];e=plane(N0);v=s*(e@[np.cos(q),np.sin(q)]);S=gibpull.fly(t0,v,mu);ob={w:F.geo['plane'][F.V.index(w)].reshape(2,6)@S for w in V11};b=None
    for t in np.arange(t0-130,t0+8,1.):
        k=int(np.argmin(abs(F.T-t)));r=gibchain.fit
        A=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(t))[[F.V.index(w) for w in V11]].reshape(-1,3);y=np.concatenate([ob[w] for w in V11]);z,*_=np.linalg.lstsq(A,y,rcond=None);h=((y-A@z)**2).sum()
        if b is None or h<b[0]:b=(h,t)
    return dict(s=s,q=q,mu=mu,lag=b[1]-t0)
if __name__=="__main__":
    F,D=positions();fin=json.load(open(root/'final.json'));best=fin['all seven'];MU=GK*best['density']*1e9*V;t0=best['t'];rng={'A':(-12,6,1.),'F1':(-70,16,4.),'F2':(-6,6,.75),'F3':(-30,70,5.),'F5':(-5,5,.75),'F6':(-6,6,.75),'O':(-56,-10,3.)};J=[];G=[]
    for k in MAIN:
        ob={v:x for v,(x,s) in D[k].items()};sg={v:err(s) for v,(x,s) in D[k].items()};a,b,h=rng[k];J.append((k,ob,sg,1e-9,t0+a,t0+b,h));J.append((k,ob,sg,MU,t0-(7 if k in ('A','F2','F5','F6') else 24),t0+(7 if k in ('A','F2','F5','F6') else 26 if k!='F3' else 70),.75 if k in ('A','F2','F5','F6') else 3.))
    for m in (MU,GK*1600*1e9*V):
        for s in (3.2,3.7,4.2,5.,6.,7.,8.5,10.,12.,14.5):
            for q in (0.,1.57,3.14,4.71):G.append((s,q,m,t0))
    with ProcessPoolExecutor(7) as ex:
        a=ex.map(scan,J);b=ex.map(curve,G);a=pd.DataFrame(a);b=pd.DataFrame(b)
    a['with']=a.mu>1e-6;a['days']=a.t-t0;a['dlo']=a.lo-t0;a['dhi']=a.hi-t0;print(a[['k','with','days','dlo','dhi','chi2']].round(1).to_string(index=False));own=a[a['with']].chi2.sum();print('own dates with this mass',round(own,1),'one date',round(best['chi2'],1),'cost',round((best['chi2']-own)/INF**2,1),'scaled for 6 conditions, p',round(float(X2.sf((best['chi2']-own)/INF**2,6)),3))
    b['m']=np.where(b.mu>MU*1.01,'published','fit');c=b.groupby(['m','s']).lag.agg(['median','min','max']).reset_index();print(c.round(1).to_string(index=False))
    json.dump(dict(apparent=a.to_dict('records'),curve=c.to_dict('records'),cost=(best['chi2']-own)/INF**2,scale=INF),open(root/'extra.json','w'),default=float)
