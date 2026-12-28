"""How far would sunlight move the forecast for January 2027? Positions with sunlight are made at the eleven visits, fitted without it, and carried on.
usage: gibsun27.py"""
from gibsun import *
from scipy.optimize import least_squares
def far(a):
    k,v,mu,t0,vis,beta,trans,jd=a;c=gibpull.setup();F=c['F'];H=np.concatenate([F.geo['plane'][F.V.index(w)].reshape(2,6) for w in vis]);G=F.g.observer(np.array([jd]))['plane'].reshape(2,6)
    y=H@path(t0,v,mu,beta,trans,vis);f=lambda x:H@gibpull.fly(t0,x,mu)-y;r=least_squares(f,v,x_scale=[1.,.1,.3],diff_step=1e-3)
    # the states are at T00; the linear map to 2027 ignores sunlight after T00, which is added as a second path below
    S=path_to(t0,v,mu,beta,trans,jd);P=path_to(t0,r.x,mu,0.,0.,jd);O=F.g.observer(np.array([jd]));return dict(k=k,trans=trans,rms_mas=1000*np.sqrt(np.mean(r.fun**2)),shift=S-P)
def path_to(t,v,mu,beta,trans,jd):
    c=gibpull.setup();F=c['F'];b=basis(F.g.body,np.array([t]))[0];w=b@(np.asarray(v)*.864);s=np.linalg.norm(w);u=w/s;y=np.r_[u*gibpull.R0,u*np.sqrt(s*s+2*mu/gibpull.R0)];T=c['tide']
    def f(x,y):
        r=y[:3];B=basis(F.g.body,np.array([x]))[0];d=np.linalg.norm(F.g.body(np.array([x]))[0])*AU;a=beta*GMS/d**2*(B[:,0]+trans*B[:,1]);return np.r_[y[3:],T(x)@r-mu*r/np.dot(r,r)**1.5+a]
    return gibpull.solve_ivp(f,(t,jd),y,method='DOP853',rtol=1e-9,atol=1e-9,max_step=30.).y[:3,-1]
if __name__=="__main__":
    F,D=positions();fin=json.load(open(root/'final.json'));best=fin['all seven'];t0=best['t'];MU=GK*best['density']*1e9*V;jd=day('2027-01-22');J=[];size=dict(A=.110,F1=.057,F2=.056,F3=.060,F5=.040,F6=.062,O=.055)
    for k in MAIN:
        z=fin['body '+k]
        for tr in (0.,.1,-.1):J.append((k,[z['vr'],z['vt'],z['vn']],MU,t0,list(D[k]),5.7e-4/(1600*size[k]*1000),tr,jd))
    with ProcessPoolExecutor(7) as ex:r=list(ex.map(far,J))
    dist=np.linalg.norm(F.g.body(np.array([jd]))[0]-F.g.earth(np.array([jd]))[0])*AU
    for q in r:q['arcsec']=float(np.linalg.norm(q.pop('shift')))/dist*206264.8
    r=pd.DataFrame(r);print('distance au',dist/AU);print(r.round(3).to_string(index=False));json.dump(r.to_dict('records'),open(root/'sun27.json','w'),default=float)
