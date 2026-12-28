"""Add up all opened visits along the orbits of the family: one launch date, launch plane fixed by A, F2, F5 and F6.
Finds members too faint for one date. July 2018 stays closed. usage: gibdeep.py [scrambled trials] [date]"""
from gibfamily import *
V9=['icxa01','icxa02','id3f01','idaq01','idaq02','idnt04','idnta2','idnta3','idnt06'];GR=[[0,1,2],[3,4],[5,6,7,8]];WT=np.array([16,9.5,6,17.5,16,14,13.5,10.5,7])
def maps():
    o=[]
    for v in V9:
        with np.load(root/f'seek-{v}.npz') as f:o.append(dict(z=np.clip(np.nan_to_num(f['z'],nan=np.nan),-4,6),s0=float(f['s0']),u=f['u'].copy(),L=float(f['L'])))
    return o
def lookup(m,en,ds=0.,flip=1):
    s=en[...,0]*m['u'][0]+en[...,1]*m['u'][1];p=-en[...,0]*m['u'][1]+en[...,1]*m['u'][0];i=np.rint((s+ds-m['s0'])/SC).astype(int);j=np.rint((flip*p+HALF)/SC).astype(int);ok=(i>=0)&(j>=0)&(i<m['z'].shape[1])&(j<m['z'].shape[0])&(np.hypot(s,p)>.45);z=np.full(s.shape,np.nan);z[ok]=m['z'][j[ok],i[ok]];return z
def mask(M,F,O,grow=1.):
    # Hide the primary's surroundings and the nine known bodies, at their fitted places in every visit.
    for m in M:
        ny,nx=m['z'].shape;y,x=np.ogrid[0:ny,0:nx];m['z'][(x*SC+m['s0'])**2+(y*SC-HALF)**2<.5**2]=np.nan
    TT=dict(O);TT['C']=(gibpredict.tracks()[2]['C'],.03)
    for k,(ob,sig) in TT.items():
        r=gibchain.fit(F,ob,sig=sig)
        for v,m in zip(V9,M):
            e,n=ob[v] if v in ob else r['pred'][F.V.index(v)];s=e*m['u'][0]+n*m['u'][1];q=-e*m['u'][1]+n*m['u'][0];ny,nx=m['z'].shape;y,x=np.ogrid[0:ny,0:nx];R=grow*{'A':.34,'B':.2,'C':.2}.get(k,.17);m['z'][(x*SC+m['s0']-s)**2+(y*SC-HALF-q)**2<R*R]=np.nan
    return M
class Stack:
    def __init__(self,F,n,t,vr=(-24,14,.08),vt=(-9,13,.006)):
        self.t=t;self.F=F;a=np.arange(*vr);b=np.arange(*vt);A,B=np.meshgrid(a,b,indexing='ij');vn=(n[0]*A+n[1]*B)/(-n[2]);self.v=np.stack([A,B,vn],-1).astype('f4');P=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(t));self.P={v:P[F.V.index(v)] for v in V9+['idnt54','idnt55']};self.x=[self.v@self.P[v].T.astype('f4') for v in V9]
    def run(self,M,ds=np.zeros(9),fl=np.ones(9),lim=5.,gmin=1.8):
        z=np.stack([lookup(m,x,d,f) for m,x,d,f in zip(M,self.x,ds,fl)]);ok=np.isfinite(z);w=WT[:,None,None]*ok;z0=np.where(ok,z,0);Z=(w*z0).sum(0)/np.sqrt(np.maximum((w**2).sum(0),1e-9));g=[]
        for k in GR:g.append((w[k]*z0[k]).sum(0)/np.sqrt(np.maximum((w[k]**2).sum(0),1e-9)))
        cov=np.stack([ok[k].sum(0)>=(len(k)+1)//2 for k in GR]).all(0);G=np.stack(g);good=cov&(Z>lim)&(G.min(0)>gmin);i,j=np.where(good);o=np.argsort(-Z[i,j]);keep=[]
        for c in o:
            q=np.array([self.x[k][i[c],j[c]] for k in (0,3,5)])
            if all(np.hypot(*(q-h['q']).T).min()>.12 for h in keep):keep.append(dict(q=q,Z=Z[i[c],j[c]],G=G[:,i[c],j[c]],z=z[:,i[c],j[c]],v=self.v[i[c],j[c]]))
            if len(keep)>60:break
        return keep
if __name__=="__main__":
    F,O=load_obs();M=maps();hide='open' not in sys.argv;M=mask(M,F,O) if hide else M;n=np.array([.2905,.0288,-1.]);S=['A','F2','F5','F6'];(c,t,p),w=best(F,O,S,True);n=np.array([p[0],p[1],-1.]);t=day(sys.argv[2]) if len(sys.argv)>2 else t;print('date',iso(t),'plane',n.round(4));K=Stack(F,n,t);print('grid',K.v.shape)
    r=K.run(M);L=[m['L'] for m in M];names={k:o['icxa01'] for k,(o,s) in O.items()};names['C']=gibpredict.tracks()[2]['C']['icxa01'];rows=[]
    for h in r:
        d={k:np.hypot(*(h['q'][0]-x)) for k,x in names.items()};k=min(d,key=d.get);fp=[]
        for v,q in zip((0,3,5),h['q']):u=M[v]['u'];fp+=[(q@u)/L[v],-q[0]*u[1]+q[1]*u[0]]
        rows.append(dict(id=k if d[k]<.12 else '',Z=h['Z'],Z15=h['G'][0],Z17=h['G'][1],Z18=h['G'][2],f15=fp[0],p15=fp[1],f17=fp[2],p17=fp[3],f18=fp[4],p18=fp[5],vr=h['v'][0],vt=h['v'][1],vn=h['v'][2],each=' '.join('%.1f'%a for a in h['z'])))
    r=pd.DataFrame(rows);r.to_csv(root/'deep.csv',index=False);print(r.round(2).to_string(index=False))
    rng=np.random.default_rng(11);nt=int(sys.argv[1]) if len(sys.argv)>1 else 10;Q=[]
    for k in range(nt):
        a=[rng.uniform(.6,4)*rng.choice([-1,1]) for g in GR];ds=np.zeros(9);fl=np.ones(9)
        for g,b in zip(GR,a):ds[g]=b;fl[g]=rng.choice([-1,1])
        Q.append([h['Z'] for h in K.run(M,ds,fl)])
    print('scrambled trials',nt,'counts above 6 per trial',np.bincount([sum(z>6 for z in q) for q in Q]).tolist(),'mean number above 5, 5.5, 6, 6.5, 7, 8:',[round(np.mean([sum(z>x for z in q) for q in Q]),2) for x in (5,5.5,6,6.5,7,8)],'| data',[int((r.Z>x).sum()) for x in (5,5.5,6,6.5,7,8)],'largest false',round(max([max(q) if q else 0 for q in Q]),1))
