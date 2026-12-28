"""The deep search with the gravity of 331P. The hidden faint sources are asked which mass and date they prefer.
All nine tracks plus O, H=Q and L are hidden, so nothing used for the mass from single bodies is reused. usage: gibdeepg.py scan|list DENSITY DATE"""
from gibpull import *
import gibpull
from gibmore import *
from scipy.interpolate import RectBivariateSpline
VOL=4/3*np.pi*.771**3
def hidemore(M):
    R=pd.read_csv(root/'deep-members.csv').set_index('name');F=gibpull.setup()['F']
    for k in ('O','H=Q','L'):
        b=R.loc[k];P=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(day(b.release)))@b[['vr','vt','vn']].to_numpy(float)
        for v,m in zip(V9,M):
            e,n=P[F.V.index(v)];s=e*m['u'][0]+n*m['u'][1];q=-e*m['u'][1]+n*m['u'][0];ny,nx=m['z'].shape;y,x=np.ogrid[0:ny,0:nx];m['z'][(x*SC+m['s0']-s)**2+(y*SC-HALF-q)**2<.17**2]=np.nan
    return M
class GStack(Stack):
    """Places in every visit for launches at time t with velocity v at large distance in the plane n, in the field of mass mu."""
    def __init__(self,F,n,t,rho,vr=(-24,16,.1),vt=(-9,13,.007),visits=V9,slow=1.8):
        mu=GK*max(rho,1e-3)*1e9*VOL;a=np.arange(*vr);b=np.arange(*vt);A,B=np.meshgrid(a,b,indexing='ij');e=plane(n);v=np.stack([A,B,(n[0]*A+n[1]*B)/(-n[2])],-1);self.v=v.astype('f4');self.F=F;self.t=t
        ls=np.linspace(np.log(slow),np.log(26.),22);th=np.linspace(-np.pi,np.pi,41);D=np.empty((len(ls),len(th),6))
        for i,l in enumerate(ls):
            for j,q in enumerate(th):
                w=np.exp(l)*(e@[np.cos(q),np.sin(q)]);D[i,j]=(fly(t,w,mu)-fly(t,w,1e-9)) if j<len(th)-1 else D[i,0]
        u=v@e;sp=np.hypot(u[...,0],u[...,1]);ang=np.arctan2(u[...,1],u[...,0]);d=np.stack([RectBivariateSpline(ls,th,D[...,c],kx=3,ky=3).ev(np.log(np.maximum(sp,slow)),ang) for c in range(6)],-1)
        L=np.column_stack([fly(t,x,1e-9) for x in np.eye(3)*5.])/5.;S=v@L.T+d;self.x=[]
        for k in visits:x=(S@F.geo['plane'][F.V.index(k)].reshape(2,6).T).astype('f4');x[sp<slow]=np.nan;self.x.append(x)
def lookup(m,en,ds=0.,flip=1):
    s=en[...,0]*m['u'][0]+en[...,1]*m['u'][1];p=-en[...,0]*m['u'][1]+en[...,1]*m['u'][0];f=np.isfinite(s);i=np.where(f,np.rint((np.nan_to_num(s)+ds-m['s0'])/SC),-1).astype(int);j=np.rint((flip*np.nan_to_num(p)+HALF)/SC).astype(int);ok=f&(i>=0)&(j>=0)&(i<m['z'].shape[1])&(j<m['z'].shape[0]);z=np.full(s.shape,np.nan);z[ok]=m['z'][j[ok],i[ok]];return z
gibdeep.lookup=lookup
def start(open_=False):
    global _F,_M
    c=gibpull.setup();_F=c['F'];_,O=load_obs();_M=mask(maps(),_F,O);_M=_M if open_ else hidemore(_M)
N0=np.array([.2926,.0339,-1.])
def one(a):
    t,rho=a;K=GStack(_F,N0,t,rho);h=K.run(_M,lim=5.);z=np.array([q['Z'] for q in h]);s=np.array([np.linalg.norm(q['v']) for q in h]);f=lambda m:float(np.clip(z[m]-5,0,None).sum());return dict(t=t,date=iso(t),rho=rho,n6=int((z>6).sum()),n7=int((z>7).sum()),power=f(s>0),slow=f(s<7),fast=f(s>=7),nslow=int((z[s<7]>6).sum()))
if __name__=="__main__":
    if sys.argv[1]=='scan':
        T=day('2011-06-20');J=[(T+.5,r) for r in (0,100,200,300,400,500,700,1000,1600)]+[(T+.5+d,340) for d in (-12,-8,-4,4,8,12)]
        with ProcessPoolExecutor(6,initializer=start) as ex:r=pd.DataFrame(ex.map(one,J))
        r.to_csv(root/'scan-mass.csv',index=False);print(r.drop(columns='t').round(1).to_string(index=False))
