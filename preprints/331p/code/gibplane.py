"""Do the launch velocities of 331P's fragments share a plane? Each body's release time and velocity are sampled from its orbit fit
and turned into fixed directions (ecliptic J2000). A plane through the origin has a normal n with n.v = 0 for every body in it."""
from gibsix import *
import gibpredict
from gibgeo import basis
def samples(F,ob,sig,n=4000,seed=5):
    rng=np.random.default_rng(seed);r=gibchain.fit(F,ob,sig=sig);k=[F.V.index(v) for v in ob];t=F.T;fine=np.arange(t[max(0,int(np.argmin(r['score']*0+r['curve']))-60)],t[min(len(t)-1,int(np.argmin(r['curve']))+60)],.25)
    c=np.interp(fine,t,r['curve']);W=np.exp(-.5*(c-c.min()));W/=W.sum();T=rng.choice(fine,n,p=W);out=[]
    for x in np.unique(T):
        m=int((T==x).sum());M=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(x))[k].reshape(-1,3)/sig;y=np.concatenate([ob[F.V[i]] for i in k])/sig;H=M.T@M+np.eye(3)/400;C=np.linalg.inv(H);v=rng.multivariate_normal(C@(M.T@y),C,m);B=basis(F.g.body,np.array([x]))[0];out.append(np.column_stack([np.full(m,x),v,v@B]))
    return np.vstack(out)
def bodies():
    q,F,T=setup(True);G,vis,TT=gibpredict.tracks();o={k:(TT[k],.012) for k in ('A','B','F1','F2','F3','F4','F5')};o['F6']=({v:x[0] for t in (T['15','E'],T['17','K'],T['18','g']) for v,x in t.items()},.02)
    return G,{k:samples(G,*x) for k,x in o.items()}
def normal(V,w=None):
    u,s,h=np.linalg.svd(V if w is None else V*w[:,None]);n=h[2];return n
if __name__=="__main__":
    F,S=bodies();ang=lambda a,b:np.rad2deg(np.arccos(np.clip(abs(a@b),0,1)))
    for k,s in S.items():print(k,'release',iso(np.median(s[:,0])),'RTN',np.median(s[:,1:4],0).round(2),'+-',s[:,1:4].std(0).round(2),'vn/vr',np.median(s[:,3]/s[:,1]).round(3),'+-',(s[:,3]/s[:,1]).std().round(3))
    N=basis(F.g.body,np.array([day('2011-06-19')]))[0][2]
    print('\nplane from pairs of bodies: tilt to the orbit normal, and out-of-plane speed of the others (cm/s)')
    for a,b in itertools.combinations(['A','F2','F5','F6'],2):
        n=np.cross(S[a][:,4:7],S[b][:,4:7]);n/=np.linalg.norm(n,axis=1)[:,None];n*=np.sign(n@N)[:,None];m=n.mean(0);m/=np.linalg.norm(m);sp=np.rad2deg(np.sqrt(((n-m)**2).sum(1).mean()))
        print(a,b,'angle between',round(np.rad2deg(np.arccos((np.median(S[a][:,4:7],0)@np.median(S[b][:,4:7],0))/np.linalg.norm(np.median(S[a][:,4:7],0))/np.linalg.norm(np.median(S[b][:,4:7],0)))),1),'tilt',round(ang(m,N),1),'spread',round(sp,1),{k:round(float(np.median(S[k][:,4:7],0)@m),2) for k in S})
    for use in (['A','F2','F5','F6'],['F2','F5','F6'],['A','F1','F2','F3','F5','F6']):
        R=[]
        for i in range(1500):R.append(normal(np.array([S[k][i*2,4:7]/np.linalg.norm(S[k][i*2,4:7]) for k in use])))
        R=np.array(R);R*=np.sign(R@N)[:,None];m=R.mean(0);m/=np.linalg.norm(m);lon,lat=np.rad2deg(np.arctan2(m[1],m[0]))%360,np.rad2deg(np.arcsin(m[2]));sp=np.rad2deg(np.sqrt(((R-m)**2).sum(1).mean()))
        print('\nplane of',use,'pole (ecliptic)',round(lon,1),round(lat,1),'spread',round(sp,1),'tilt to orbit normal',round(ang(m,N),1));print('  out-of-plane angle (deg):',{k:round(float(np.rad2deg(np.arcsin(np.median(S[k][:,4:7],0)@m/np.linalg.norm(np.median(S[k][:,4:7],0))))),1) for k in S})
    pd.concat([pd.DataFrame(s,columns=['release','vr','vt','vn','x','y','z']).assign(body=k) for k,s in S.items()]).to_csv(root/'launch-samples.csv.gz',index=False)
