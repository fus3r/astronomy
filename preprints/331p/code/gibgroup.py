"""July 2018 test of the faint family members as a group. Signal at the exact predicted places, no searching, summed over members.
Reference: the same pattern moved as a whole to 3,000 random places on the same strips. usage: gibgroup.py NAME VISIT [VISIT...]"""
import hashlib
import gibseek
from gibmore import *
PLAN=Path('plans');NEW=['N1','N2','N3','N4','N7','N8','N9','N10','N11','N12','N13'];LET=['O','H=Q','L']
def frozen():
    for l in (PLAN/'gibbs-deep.sha256').read_text().split('\n'):
        if l.strip():h,f=l.split(None,1);assert hashlib.sha256(Path(f.strip()).read_bytes()).hexdigest()==h,f
def main(name,visits,check=True):
    if check:frozen();gibseek.CLOSED=()
    R=pd.read_csv(root/'deep-members.csv').set_index('name');F,O=load_obs();P0=pd.concat([pd.read_csv(root/'track-predictions.csv'),pd.read_csv(root/'track-predictions-6.csv')]);M=[]
    for v in visits:
        if not (root/f'seek-{v}.npz').exists():q,n,_=gibseek.visit(v);q.to_csv(root/f'seek-peaks-{v}.csv',index=False);print(v,'frames',n)
        with np.load(root/f'seek-{v}.npz') as f:m=dict(z=np.clip(f['z'],-4,6),s0=float(f['s0']),u=f['u'].copy(),L=float(f['L']))
        ny,nx=m['z'].shape;y,x=np.ogrid[0:ny,0:nx];hide=[(0,0,.5)]+[(r.e*m['u'][0]+r.n*m['u'][1],-r.e*m['u'][1]+r.n*m['u'][0],{'A':.34}.get(r.fragment,.17)) for r in P0[P0.visit==v].itertuples()];keep=m['z'].copy()
        pos={}
        for k in NEW+LET:
            if check:e,n=R.loc[k,'e_'+v],R.loc[k,'n_'+v]
            else:b=R.loc[k];e,n=np.einsum('ij,jl->il',F.geo['plane'][F.V.index(v)],F.g.initial(day(b.release)))@b[['vr','vt','vn']].to_numpy(float)
            pos[k]=(e*m['u'][0]+n*m['u'][1],-e*m['u'][1]+n*m['u'][0])
        for s,p,rad in hide:m['z'][(x*SC+m['s0']-s)**2+(y*SC-HALF-p)**2<rad*rad]=np.nan
        m['pos']=pos;M.append(m)
    M=smooth(M)
    def at(m,s,p):
        c=[[(p+HALF)/SC],[(s-m['s0'])/SC]];ok=ndi.map_coordinates(m['ok'],c,order=1,cval=0.)[0];return ndi.map_coordinates(m['f'],c,order=1,cval=0.)[0]/ok if ok>.5 else np.nan
    def one(k,ds=0.,dp=0.):
        z=[at(m,m['pos'][k][0]+ds,m['pos'][k][1]+dp) for m in M];z=[a for a in z if np.isfinite(a)];return sum(z)/np.sqrt(len(z)) if z else np.nan
    def group(ds=0.,dp=0.,S=NEW):
        z=np.array([one(k,ds,dp) for k in S]);z=z[np.isfinite(z)];return z.sum()/np.sqrt(max(1,len(z))),len(z)
    each={k:one(k) for k in NEW+LET};S,n=group();rng=np.random.default_rng(331);null=[]
    while len(null)<3000:
        a=group(rng.uniform(.5,6.)*rng.choice([-1,1]),rng.uniform(-.3,.3))
        if a[1]>=max(3,n-3):null.append(a[0])
    null=np.array(null);print(name,visits,'members covered',n,'group signal',round(S,2),'| moved patterns: mean',round(null.mean(),2),'sd',round(null.std(),2),'99%',round(np.quantile(null,.99),2),'largest',round(null.max(),2),'p =',round((1+(null>=S).sum())/(1+len(null)),4));print({k:round(v,1) for k,v in each.items()})
    pd.DataFrame(dict(name=list(each),z=list(each.values()))).to_csv(root/f'group-{name}.csv',index=False);np.savetxt(root/f'group-null-{name}.txt',null,fmt='%.3f')
if __name__=="__main__":main(sys.argv[1],sys.argv[2:],check=sys.argv[1]!='rehearsal')
