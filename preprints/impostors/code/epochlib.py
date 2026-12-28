"""Static pair test for the WC510 star and its neighbours with an external line-spread library."""
import geprofile
from gefit import *
from concurrent.futures import ProcessPoolExecutor
import warnings,glob; warnings.filterwarnings('ignore')
E=Path('epoch');TARGET=3318035546681086336
def windows(sid,tab,g,col):
    o=pd.Series(dict(key=str(sid),phot_g_mean_mag=g,bp_rp=col,two=1.,period=1000.,eccentricity=0.,t_periastron=0.,semi_major_axis=1.,a_thiele_innes=1.,b_thiele_innes=0.,f_thiele_innes=0.,g_thiele_innes=1.));o.name=sid
    return star(o,tab)
def gen_faint(tab):
    """geprofile.gen with the lower flux limit of a G=15 star."""
    import inspect
    raise NotImplementedError
src=open(geprofile.__file__).read();src=src[src.index('def gen(tab):'):src.index('@lru_cache')].replace("if not (1.e4<flux<3.e6):continue","if not (3.e2<flux<3.e6):continue").replace('def gen(','def gen_low(')
exec(src,geprofile.__dict__);geprofile.gen=geprofile.gen_low
def fit(w):
    v=w[(abs(w.mismatch)<.05)&np.isfinite(w.w13)&(w.flux>5e2)].copy();v=v[v.groupby('tid').row.transform('size')>=4].sort_values('year').reset_index(drop=True)
    if v.tid.nunique()<18:return None
    y=measure(v,'13');B=design(v,'angle');th=np.deg2rad(2*v.theta.to_numpy());X=np.column_stack([np.cos(th),np.sin(th)]);Z=np.column_stack([X,B]);r=np.ones(len(y))
    for k in range(6):
        q=np.sqrt(r);c=np.linalg.lstsq(Z*q[:,None],y*q,rcond=1e-9)[0];u=y-Z@c;s=max(10.,1.4826*np.median(abs(u-np.median(u))));r=1/np.sqrt(1+(u/(1.8*s))**2)
    g=np.cumsum(np.r_[False,np.diff(v.year.to_numpy())>1./365.25]);J=[]
    for b in np.unique(g):
        m=g!=b;q=np.sqrt(r[m]);J.append(np.linalg.lstsq(Z[m]*q[:,None],y[m]*q,rcond=1e-9)[0][:2])
    J=np.array(J);C=(len(J)-1)*np.cov(J.T,bias=True);proj=lambda a:(c[:2]@[np.cos(2*np.deg2rad(a)),np.sin(2*np.deg2rad(a))],np.sqrt(np.array([np.cos(2*np.deg2rad(a)),np.sin(2*np.deg2rad(a))])@C@[np.cos(2*np.deg2rad(a)),np.sin(2*np.deg2rad(a))]))
    A=np.hypot(*c[:2]);pa=np.rad2deg(.5*np.arctan2(c[1],c[0]))%180;out=dict(n=v.tid.nunique(),days=len(J),c=c[0],s=c[1],ec=np.sqrt(C[0,0]),es=np.sqrt(C[1,1]),amp=A,pa=pa,rms=s)
    for a in (7,73,100):out[f'p{a}'],out[f'e{a}']=proj(a)
    return out
def one(a):
    path,name,info=a
    with ZipFile(path) as z,fits.open(io.BytesIO(z.read(name)),memmap=False) as t:
        sid=int(name.split('_')[-1].split('.')[0])
        try:r=fit(windows(sid,t[1].data,*info[sid]))
        except ValueError as e:r=None
    return dict(source_id=sid,**(r or {}))
if __name__=="__main__":
    f=pd.read_csv(E/'field.csv').set_index('source_id');info={k:(r.phot_g_mean_mag,r.bp_rp) for k,r in f.iterrows()}
    jobs=[(p,n,info) for p in sorted(glob.glob('epoch/stars*.zip'))+['epoch/target.zip'] for n in ZipFile(p).namelist() if n.endswith('.fits')]
    with ProcessPoolExecutor(5) as ex:d=pd.DataFrame(ex.map(one,jobs,chunksize=4)).drop_duplicates('source_id')
    d.to_csv(E/'library.csv',index=False);g=d[d.amp.notna()];t=g[g.source_id==TARGET].iloc[0];c=g[g.source_id!=TARGET]
    print('analysable',len(c),'of',len(d)-1);print(t.round(2).to_dict())
    n=int((c.amp>=t.amp).sum());print('amplitude rank',n+1,'of',len(c)+1,'=',round((n+1)/(len(c)+1),4),' control amplitude quantiles',c.amp.quantile([.5,.9,.95,.99]).round(1).to_dict())
    m=c[(c.p7>=t.p7)];print('projection on 7 deg: as large in',len(m),' stars')
