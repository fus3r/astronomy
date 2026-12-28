"""Chains of 331P fragments through all epochs before July 2018, with a chance rate from scrambled positions.
A chain needs a source in December 2015, one seen in both 2017 visits and one seen in two or more 2018 visits, all on one orbit released at one time.
February 2016 is not used in the fit. It is a check. usage: gibchain.py [trials]"""
from giblink import *
SIG=.02
def fit(F,obs,sig=SIG,prior=20.):
    k=[F.V.index(v) for v in obs];y=np.concatenate([obs[F.V[i]] for i in k])/sig;A=F.M[:,k].reshape(len(F.T),-1,3)/sig
    H=np.einsum('tij,tik->tjk',A,A)+np.eye(3)/prior**2;b=np.einsum('tij,i->tj',A,y);v=np.linalg.solve(H,b[...,None])[...,0];r=y-np.einsum('tij,tj->ti',A,v);c=(r*r).sum(1);s=c+(v*v).sum(1)/prior**2;j=int(np.argmin(s))
    return dict(chi2=c[j],score=s[j],j=j,t=F.T[j],v=v[j],curve=s,pred=F.M[j]@v[j],vs=v)
def window(F,r,d=4.):
    ok=F.T[r['curve']<r['score']+d];return ok.min(),ok.max()
def run(F,E1,A,B,limit,flip=None):
    out=[]
    for i,(e,n) in enumerate(E1):
        for a,b in itertools.product(range(len(A)),range(len(B))):
            ob={'icxa01':np.array([e,n])}|A[a]|B[b];r=fit(F,ob)
            if r['chi2']<limit:out.append((i,a,b,r))
    return out
if __name__=="__main__":
    trials=int(sys.argv[1]) if len(sys.argv)>1 else 200;q=table();vis=q.groupby('visit').jd.first().to_dict();g=Geometry();F=Fit(g,vis)
    a0=[x for x in groups(q,MID,2)];b0=[x for x in groups(q,NEW,2)];pos=lambda x:{r.visit:np.array([r.e,r.n]) for r in x.itertuples()}
    A=[pos(x) for x in a0];B=[pos(x) for x in b0];e=q[(q.visit=='icxa01')&(q.sn>5)&(np.minimum(q.h0,q.h1)>2.5)&(abs(q.s)>1.2)&(abs(q.p)<1.3)].reset_index(drop=True);E1=e[['e','n']].to_numpy()
    limit=20.;C=run(F,E1,A,B,limit);rows=[]
    for i,a,b,r in C:
        w=window(F,r);z=at('id3f01',*r['pred'][F.V.index('id3f01')],r=.08);rows.append(dict(f15=e.f[i],p15=e.p[i],sn15=e.sn[i],f17=a0[a].f.mean(),p17=a0[a].p.mean(),f18=b0[b].f.mean(),p18=b0[b].p.mean(),ids='/'.join([e.id[i] or '-',''.join(sorted(set(a0[a].id)-{''})) or '-',''.join(sorted(set(b0[b].id)-{''})) or '-']),n=2+2*len(A[a])+2*len(B[b]),chi2=r['chi2'],release=iso(r['t']),lo=iso(w[0]),hi=iso(w[1]),speed=np.linalg.norm(r['v']),vr=r['v'][0],vt=r['v'][1],vn=r['v'][2],sn16=z[0],d16=np.hypot(z[1],z[2])))
    o=pd.DataFrame(rows).sort_values('chi2');o.to_csv(root/'chains.csv',index=False);print('sources',len(E1),len(A),len(B),'chains',len(o));print(o.round(2).to_string(index=False))
    # chance: move every December 2015 source by its own random step along the trail and mirror it at random
    rng=np.random.default_rng(331);L=e.L[0];d=load('icxa01');u=np.array([d.Ae.mean(),d.An.mean()])/L;m=np.array([-u[1],u[0]]);keep=e.id.eq('').to_numpy()
    fa=[k for k,x in enumerate(a0) if set(x.id)<={''}];fb=[k for k,x in enumerate(b0) if set(x.id)<={''}];cnt=[]
    for k in range(trials):
        s=e.s[keep].to_numpy()+rng.uniform(.3,3.,keep.sum())*rng.choice([-1,1],keep.sum());p=e.p[keep].to_numpy()*rng.choice([-1,1],keep.sum());cnt.append(len(run(F,s[:,None]*u+p[:,None]*m,[A[x] for x in fa],[B[x] for x in fb],limit)))
    real=sum(1 for i,a,b,r in C if keep[i] and a in fa and b in fb);cnt=np.array(cnt);print('unlabelled chains',real,'chance mean',cnt.mean().round(3),'largest',cnt.max(),'trials with as many',int((cnt>=real).sum()),'of',trials)
