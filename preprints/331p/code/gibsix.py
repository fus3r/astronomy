"""Chance rate of the letter chains, and the July forecast of the sixth body (E = K). usage: gibsix.py chance TRIALS | gibsix.py predict"""
from gibletters import *
def setup(full=False):
    q=table();vis=q.groupby('visit').jd.first().to_dict();ref=pd.read_csv(root/'per-frame.csv');ref=ref[(ref.model=='direct')&(ref.which=='full')].groupby('visit').jd.mean()
    if full:
        for v in ('icxa02','idnt06','idnt54','idnt55'):vis[v]=ref[v]
    F=Fit(Geometry(),vis);T={}
    for nm,S,V in (('15',S15,V15),('17',S17,V17),('18',S18,V18)):
        for k,(f,p) in S.items():T[nm,k]=pick(q,V,f,p)
    return q,F,T
def count(F,E1,T,lim=2.1):
    """Largest one-to-one set of chains below the limit, and the number of chains."""
    hit=[]
    for i,e in enumerate(E1):
        for b in S17:
            for c in S18:
                ob={'icxa01':e}|{v:x[0] for t in (T['17',b],T['18',c]) for v,x in t.items()};z=gibchain.fit(F,ob,sig=.012 if b!='K' else .02);d=2*len(ob)-4
                if z['chi2']/d<lim:hit.append((z['chi2']/d,i,b,c))
    hit.sort();u=[]
    for h in hit:
        if all(h[1]!=x[1] and h[2]!=x[2] and h[3]!=x[3] for x in u):u.append(h)
    return len(u),len(hit)
def trial(seed):
    global _S
    if '_S' not in globals():_S=setup()
    q,F,T=_S;rng=np.random.default_rng(seed);L=q[q.visit=='icxa01'].L.iloc[0];d=load('icxa01');u=np.array([d.Ae.mean(),d.An.mean()])/L;m=np.array([-u[1],u[0]]);E1=[]
    for k in S15:
        x=T['15',k]['icxa01'][0];s,p=x@u,x@m;s+=rng.uniform(.3,3.)*rng.choice([-1,1]);p*=rng.choice([-1,1]);E1.append(s*u+p*m)
    return count(F,E1,T)
if __name__=="__main__":
    if sys.argv[1]=='chance':
        q,F,T=setup();real=count(F,[T['15',k]['icxa01'][0] for k in S15],T);print('real: one-to-one chains, all chains',real,flush=True);n=int(sys.argv[2])
        with ProcessPoolExecutor(7) as ex:r=np.array(list(ex.map(trial,range(1000,1000+n),chunksize=2)))
        print('trials',n,'one-to-one chains: mean',r[:,0].mean().round(3),'largest',r[:,0].max(),'counts',np.bincount(r[:,0]).tolist());np.savetxt(root/'letters-chance.txt',r,fmt='%d')
    else:
        q,F,T=setup(True);ob={v:x[0] for t in (T['15','E'],T['17','K'],T['18','g']) for v,x in t.items()};pr=[]
        for sig in (.012,.02):
            r=gibchain.fit(F,ob,sig=sig);w=window(F,r,4.);print('sixth body, error',sig,'chi2',round(r['chi2'],1),'dof',2*len(ob)-4,'release',iso(r['t']),'95%',iso(w[0]),iso(w[1]),'speed',round(np.linalg.norm(r['v']),1),r['v'].round(1))
        W=np.exp(-.5*(r['curve']-r['score']));W/=W.sum()
        for v in ('icxa02','id3f01','idnt04','idnta2','idnta3','idnt06','idnt54','idnt55'):
            i=F.V.index(v);P=np.einsum('tij,tj->ti',F.M[:,i],r['vs']);m=W@P;C=np.einsum('t,ti,tj->ij',W,P-m,P-m);pr.append(dict(fragment='F6',visit=v,e=m[0],n=m[1],se_e=C[0,0]**.5,se_n=C[1,1]**.5))
        p=pd.DataFrame(pr);p.to_csv(root/'track-predictions-6.csv',index=False);print(p.round(3).to_string(index=False))
