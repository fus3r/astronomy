"""Final catalogue of 331P: all eleven Hubble visits, July 2018 included, with the gravity of the primary.
usage: gibfinal.py search TRIALS | gibfinal.py scan"""
from gibdeepg import *
import gibdeep,gibdeepg
V11=V9+['idnt54','idnt55'];GR11=[[0,1,2],[3,4],[5,6,7,8,9,10]];WT11=np.array([16,9.5,6,17.5,16,14,13.5,10.5,7,6,6.])
gibdeep.V9=V11;gibdeep.GR=GR11;gibdeep.WT=WT11
RHO=333.;DATE=day('2011-06-20')+.5
def maps11():
    o=[]
    for v in V11:
        with np.load(root/f'seek-{v}.npz') as f:o.append(dict(z=np.clip(f['z'],-4,6),s0=float(f['s0']),u=f['u'].copy(),L=float(f['L'])))
    return o
def blank(M,F,places,rad):
    for v,m in zip(V11,M):
        ny,nx=m['z'].shape;y,x=np.ogrid[0:ny,0:nx]
        for k,P in places.items():
            e,n=P[v];s=e*m['u'][0]+n*m['u'][1];q=-e*m['u'][1]+n*m['u'][0];R=rad.get(k,.17);m['z'][(x*SC+m['s0']-s)**2+(y*SC-HALF-q)**2<R*R]=np.nan
        m['z'][(x*SC+m['s0'])**2+(y*SC-HALF)**2<.5**2]=np.nan
    return M
def known():
    F,O=load_obs();TT=dict(O);TT['C']=(gibpredict.tracks()[2]['C'],.03);pl={}
    for k,(ob,sig) in TT.items():
        r=gibchain.fit(F,ob,sig=sig);pl[k]={v:(ob[v] if v in ob else r['pred'][F.V.index(v)]) for v in V11}
    return F,pl
def begin():
    global _F,_M
    _F=gibpull.setup()['F'];_,pl=known();_M=blank(maps11(),_F,pl,{'A':.34,'B':.2,'C':.2})
def run(K,M,ds=None,fl=None,lim=5.):
    return K.run(M,np.zeros(11) if ds is None else ds,np.ones(11) if fl is None else fl,lim=lim)
def trial(seed):
    global _K
    if '_K' not in globals():_K=GStack(_F,N0,DATE,RHO,visits=V11,vr=(-24,16,.07),vt=(-9,13,.005))
    rng=np.random.default_rng(seed);ds=np.zeros(11);fl=np.ones(11)
    for g in GR11:ds[g]=rng.uniform(.6,4)*rng.choice([-1,1]);fl[g]=rng.choice([-1,1])
    return [float(h['Z']) for h in run(_K,_M,ds,fl)]
def one(a):
    t,x,y,rho=a;K=GStack(_F,np.array([x,y,-1.]),t,rho,visits=V11,vr=(-24,16,.12),vt=(-9,13,.008));z=np.array([h['Z'] for h in run(K,_M)]);return dict(date=iso(t),t=t,x=x,y=y,rho=rho,n6=int((z>6).sum()),n7=int((z>7).sum()),power=float(np.clip(z-5,0,None).sum()))
if __name__=="__main__":
    if sys.argv[1]=='search':
        nt=int(sys.argv[2])
        with ProcessPoolExecutor(2,initializer=begin) as ex:
            q=ex.map(trial,range(nt),chunksize=2);begin();K=GStack(_F,N0,DATE,RHO,visits=V11,vr=(-24,16,.07),vt=(-9,13,.005));r=run(K,_M,lim=5.);rows=[]
            for h in r:
                d=dict(Z=h['Z'],Z15=h['G'][0],Z17=h['G'][1],Z18=h['G'][2]);
                for tag,i,k in (('15',0,0),('17',3,1),('18',5,2)):u=_M[i]['u'];x=h['q'][k];d['f'+tag]=(x@u)/_M[i]['L'];d['p'+tag]=-x[0]*u[1]+x[1]*u[0]
                d.update(vr=h['v'][0],vt=h['v'][1],vn=h['v'][2],speed=np.linalg.norm(h['v']),each=' '.join('%.1f'%a for a in h['z']));rows.append(d)
            r=pd.DataFrame(rows);r.to_csv(root/'final-search.csv',index=False);print(r.round(2).to_string(index=False));Q=list(q)
        X=(5,5.5,6,6.5,7,8);print('moved images',nt,'mean above',dict(zip(X,[round(float(np.mean([sum(z>x for z in a) for a in Q])),3) for x in X])),'| data',dict(zip(X,[int((r.Z>x).sum()) for x in X])),'| above 6 per trial',np.bincount([sum(z>6 for z in a) for a in Q]).tolist(),'largest',round(max(max(a) if a else 0 for a in Q),1));json.dump(Q,open(root/'final-null.json','w'))
    else:
        X,Y=N0[0],N0[1];J=[(DATE+d,X,Y,RHO) for d in (-30,-24,-18,-14,-10,-7,-5,-3,-1.5,0,1.5,3,5,7,10,14,18,24,30)]+[(DATE,x,Y,RHO) for x in (-.6,-.4,-.2,0,.1,.18,.22,.25,.27,.31,.33,.36,.4,.5,.6,.8)]
        with ProcessPoolExecutor(7,initializer=begin) as ex:r=pd.DataFrame(ex.map(one,J))
        r.to_csv(root/'final-scan.csv',index=False);print(r.drop(columns=['t','rho']).round(2).to_string(index=False))
