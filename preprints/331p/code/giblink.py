"""Link faint fragments of 331P between epochs with one release time and velocity each. July 2018 is not read here.
A link uses a source seen in both 2017 visits and one seen in at least two of the 2018 visits before July.
It is tested against the 2015-16 images, at the place the fitted orbit predicts."""
import sys,itertools
from gibseek import *
from gibgeo import Geometry,day,iso
SIG=.03                                   # arcsec per coordinate, from the scatter of A, B and C
OLD=['icxa01','icxa02','id3f01'];MID=['idaq01','idaq02'];NEW=['idnt04','idnta2','idnta3','idnt06']
def table():
    q=pd.concat([pd.read_csv(root/f'seek-peaks-{v}.csv') for v in OLD+MID+NEW if (root/f'seek-peaks-{v}.csv').exists()]);return q[~q.visit.isin(CLOSED)].drop_duplicates(['visit','s','p']).fillna({'id':''}).reset_index(drop=True)
def groups(q,V,need,tol=.012,ptol=.10,lim=4.5):
    """Sources seen at the same scaled place in at least `need` visits of one epoch."""
    a=q[q.visit.isin(V)&(q.sn>lim)&(abs(q.s)>1.2)&(np.minimum(q.h0,q.h1)>2)&(abs(q.p)<1.3)].copy();out=[];used=set()
    for r in a.sort_values('sn',ascending=False).itertuples():
        if r.Index in used:continue
        g=a[(abs(a.f-r.f)*r.L<np.maximum(.12,tol*abs(r.f)*r.L))&(abs(a.p-r.p)<ptol)&~a.index.isin(used)];g=g.sort_values('sn',ascending=False).drop_duplicates('visit')
        if g.visit.nunique()>=need:used|=set(g.index);out.append(g)
    return out
class Fit:
    def __init__(self,g,visits):
        self.g=g;self.V=list(visits);self.jd=np.array([visits[v] for v in self.V]);self.geo=g.observer(self.jd);self.T=np.r_[np.arange(day('2009-06-01'),day('2010-10-01'),15.),np.arange(day('2010-10-01'),day('2011-05-15'),3.),np.arange(day('2011-05-15'),day('2011-08-15'),.5),np.arange(day('2011-08-15'),day('2012-03-15'),3.),np.arange(day('2012-03-15'),day('2012-04-20'),.5),np.arange(day('2012-04-20'),day('2013-01-01'),3.),np.arange(day('2013-01-01'),day('2015-06-01'),15.)]
        self.M=np.stack([np.einsum('kij,jl->kil',self.geo['plane'],g.initial(t)) for t in self.T])          # release time, visit, (e,n), velocity
    def solve(self,obs,vmax=60.,prior=15.):
        """obs: {visit:(e,n)}. A weak prior on the speed (cm/s) keeps short arcs sensible. Returns the best release and its prediction for all visits."""
        k=[self.V.index(v) for v in obs];y=np.concatenate([obs[self.V[i]] for i in k]);best=None;chi=[]
        for j,t in enumerate(self.T):
            A=self.M[j][k].reshape(-1,3)/SIG;H=A.T@A+np.eye(3)/prior**2;v=np.linalg.solve(H,A.T@(y/SIG));r=y/SIG-A@v;c=r@r;chi.append(c+v@v/prior**2)
            if best is None or chi[-1]<best[0]:best=(chi[-1],c,j,v,H)
        s,c,j,v,H=best;return dict(chi2=c,score=s,t=self.T[j],v=v,pred=self.M[j]@v,cov=np.einsum('kil,lm,kjm->kij',self.M[j],np.linalg.inv(H),self.M[j]),chi=np.array(chi))
def at(v,e,n,cache={},r=.10):
    """Highest signal within r arcsec of a sky position in the stack of visit v."""
    if v not in cache:
        with np.load(root/f'seek-{v}.npz') as f:cache[v]={k:f[k] for k in f.files}
    f=cache[v];ux,uy=f['u'];s=e*ux+n*uy;p=-e*uy+n*ux;i=int(round((s-float(f['s0']))/SC));j=int(round((p+HALF)/SC));k=int(round(r/SC));z=f['z']
    if j-k<0 or i-k<0 or j+k+1>z.shape[0] or i+k+1>z.shape[1]:return np.nan,np.nan,np.nan
    w=np.nan_to_num(z[j-k:j+k+1,i-k:i+k+1],nan=-9);a,b=np.unravel_index(np.argmax(w),w.shape);return float(w[a,b]),(b-k)*SC,(a-k)*SC
if __name__=="__main__":
    q=table();vis=q.groupby('visit').jd.first().to_dict();g=Geometry();F=Fit(g,vis);A=groups(q,MID,2);B=groups(q,NEW,2);old=[v for v in OLD if v in vis]
    print('visits',{k:round(v,2) for k,v in vis.items()});show=lambda x:f"f={x.f.mean():+.3f} p={x.p.mean():+.2f} sn={'/'.join(f'{z:.1f}' for z in x.sn)} {set(x.id)-{''} or ''}"
    print('2017 sources');[print('  ',show(x)) for x in sorted(A,key=lambda x:x.f.mean())];print('2018 sources');[print('  ',show(x)) for x in sorted(B,key=lambda x:x.f.mean())]
    def link(A,B,shift=None):
        o=[]
        for a,b in itertools.product(A,B):
            ob={r.visit:np.array([r.e,r.n]) for r in pd.concat([a,b]).itertuples()};r=F.solve(ob);n=2*len(ob)
            if r['chi2']>n+12 or np.linalg.norm(r['v'])>60:continue
            h=[at(v,*r['pred'][F.V.index(v)]) for v in old];o.append(dict(f17=a.f.mean(),p17=a.p.mean(),f18=b.f.mean(),p18=b.p.mean(),id17='/'.join(sorted(set(a.id)-{''})),id18='/'.join(sorted(set(b.id)-{''})),n=n,chi2=r['chi2'],release=iso(r['t']),speed=np.linalg.norm(r['v']),vr=r['v'][0],vt=r['v'][1],vn=r['v'][2],**{v:z[0] for v,z in zip(old,h)},**{'d_'+v:np.hypot(z[1],z[2]) for v,z in zip(old,h)}))
        return pd.DataFrame(o)
    z=link(A,B);z.to_csv(root/'links.csv',index=False);print(z.round(3).to_string(index=False))
