"""How far could sunlight pressure and uneven re-emission of heat move the apparent launch date of a fragment?
Adds an acceleration beta*GM/r^2 away from the Sun and a tenth of it along the orbit (a generous thermal drift). Writes gibbs/sun.json. usage: gibsun.py"""
from giblag import *
AU=149597870.7;GMS=1.32712440018e11*86400.**2      # km, km^3/day^2
def path(t,v,mu,beta,trans,vis):
    c=gibpull.setup();F=c['F'];b=basis(F.g.body,np.array([t]))[0];w=b@(np.asarray(v)*.864);s=np.linalg.norm(w);u=w/s;y=np.r_[u*gibpull.R0,u*np.sqrt(s*s+2*mu/gibpull.R0)];T=c['tide']
    def f(x,y):
        r=y[:3];B=basis(F.g.body,np.array([x]))[0];d=np.linalg.norm(F.g.body(np.array([x]))[0])*AU;a=beta*GMS/d**2*(B[:,0]+trans*B[:,1]);return np.r_[y[3:],T(x)@r-mu*r/np.dot(r,r)**1.5+a]
    return gibpull.solve_ivp(f,(t,gibpull.T00),y,method='DOP853',rtol=1e-9,atol=1e-9,max_step=30.).y[:,-1]
def job(a):
    k,v,mu,t0,vis,beta,trans=a;c=gibpull.setup();F=c['F'];H=[F.geo['plane'][F.V.index(w)].reshape(2,6) for w in vis];S=path(t0,v,mu,beta,trans,vis);S0=path(t0,v,mu,0.,0.,vis);y=np.concatenate([h@S for h in H]);y0=np.concatenate([h@S0 for h in H]);out=[]
    g=np.arange(t0-60,t0+25,.5)
    for z in (y,y0):
        c2=[]
        for t in g:
            A=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(t))[[F.V.index(w) for w in vis]].reshape(-1,3);q,*_=np.linalg.lstsq(A,z,rcond=None);c2.append(((z-A@q)**2).sum())
        s=CubicSpline(g,np.sqrt(c2));x=np.arange(g[0],g[-1],.02);out.append(x[int(np.argmin(s(x)))]-t0)
    return dict(k=k,beta=beta,trans=trans,with_sun=out[0],without=out[1],shift=out[0]-out[1],mas=1000*float(np.abs(y-y0).max()))
if __name__=="__main__":
    F,D=positions();fin=json.load(open(root/'final.json'));best=fin['all seven'];t0=best['t'];MU=GK*best['density']*1e9*V;J=[]
    # radius 40 m at 1,600 kg/m^3, the smallest size in the published list
    b=5.7e-4/(1600*40.)
    for k in MAIN:
        z=fin['body '+k]
        for tr in (0.,.1,-.1):J.append((k,[z['vr'],z['vt'],z['vn']],MU,t0,list(D[k]),b,tr))
    with ProcessPoolExecutor(7) as ex:r=pd.DataFrame(ex.map(job,J))
    print('beta',b);print(r.round(3).to_string(index=False));json.dump(dict(beta=b,rows=r.to_dict('records')),open(root/'sun.json','w'),default=float)
