"""Store a narrow unresampled strip around the 331P trail. No search in this file."""
from gibhold import *
from gibpast import rawhd,readpart,requests
folder=root/'strip';folder.mkdir(exist_ok=True)
def wcs_plane(w,ra,de,x,y):
    # RA projected with cos(delta0) as in the fitted relative positions.
    a,b=w.all_pix2world(x,y,0)
    return (a-ra)*3600.*np.cos(np.deg2rad(de)),(b-de)*3600.
def pixels(w,ra,de,Ae,An):
    x,y=w.all_world2pix(ra+Ae*np.array([-.91,2.01])/3600./np.cos(np.deg2rad(de)),de+An*np.array([-.91,2.01])/3600.,0,tolerance=1.e-6)
    flip=abs(x[1]-x[0])<abs(y[1]-y[0])
    if flip:x,y=y,x
    slope=(y[1]-y[0])/(x[1]-x[0])
    i=np.arange(int(np.floor(min(x))),int(np.ceil(max(x)))+1)
    j=np.rint(y[0]+slope*(i-x[0])).astype(int)
    half=int(np.ceil(64*np.hypot(slope,1.)))
    j=j[None,:]+np.arange(-half,half+1)[:,None]
    u,v=(j,np.broadcast_to(i,j.shape)) if flip else (np.broadcast_to(i,j.shape),j)
    return u,v,dict(flip=flip,slope=slope,refx=x[0],refy=y[0],start=i[0],half=half)
def coordinates(w,ra,de,x,y):
    # Bicubic splines on a sparse grid in original detector coordinates.
    i=np.linspace(x.min(),x.max(),int(np.ceil(np.ptp(x)/25))+1)
    j=np.linspace(y.min(),y.max(),int(np.ceil(np.ptp(y)/25))+1)
    ec,nc=wcs_plane(w,ra,de,*np.meshgrid(i,j))
    outputs=dict(u=i,v=j,ec=ec,nc=nc)
    rng=np.random.default_rng(76356)
    k=rng.choice(x.size,400,replace=False)
    xx=x.ravel()[k];yy=y.ravel()[k]
    e,n=wcs_plane(w,ra,de,xx,yy)
    err=max(np.abs(RectBivariateSpline(j,i,g).ev(yy,xx)-h).max() for g,h in ((ec,e),(nc,n)))
    outputs['err']=err
    assert err<.0004,err
    return outputs
def extract(tag,Ae,An):
    save=folder/(tag+'.npz')
    if save.exists():return True
    # Use the measured position of the primary saved with each public exposure.
    with open(root/'exposures.csv') as table:
        import csv
        r = next(x for x in csv.DictReader(table) if x['obs_id'] == tag)
    ra, de = float(r['ra_deg']), float(r['dec_deg'])
    p, header, ranges = rawhd(tag)
    w, x, y = header
    u,v,meta=pixels(w,ra,de,Ae,An)
    common=(u>=0)&(u<4096)&(v>=0)&(v<2051)
    knots=coordinates(w,ra,de,u,v)
    lo=int(v[common].min());hi=int(v[common].max()+1)
    area={'obs_id':tag,'Ae':Ae,'An':An,'lo':lo,'hi':hi,**knots,**meta}
    for name in ['SCI','DQ']:
        h,pos=ranges[name];b=abs(h['BITPIX'])//8
        payload=readpart(tag,pos+lo*4096*b,pos+hi*4096*b)
        z=np.frombuffer(payload,dtype='>f4' if name=='SCI' else '>i2').reshape(-1,4096)
        a=np.full(v.shape,0 if name=='SCI' else 1,dtype=z.dtype)
        a[common]=z[v[common]-lo,u[common]]
        area[name]=a
    np.savez_compressed(save,**area)
    print(tag,lo,hi,'coverage',round(common.mean(),3),'err_mas',round(knots['err']*1000.,4),'KB',save.stat().st_size//1000,flush=True)
    return True
def readstrip(tag):
    with np.load(folder/(tag+'.npz')) as f:
        a=f['SCI'].astype(float);dq=f['DQ']
        i=np.arange(a.shape[1])+int(f['start'])
        j=np.rint(f['refy']+f['slope']*(i-f['refx'])).astype(int)
        j=j[None,:]+np.arange(a.shape[0])[:,None]-int(f['half'])
        x,y=(j,np.broadcast_to(i,j.shape)) if f['flip'] else (np.broadcast_to(i,j.shape),j)
        e,n=[RectBivariateSpline(f['v'],f['u'],f[g]).ev(y,x) for g in ('ec','nc')]
        return a,dq,x,y,e,n
def run(keys):
    d=pd.read_csv(root/'per-frame.csv')
    a=d[(d.model=='direct')&(d.which=='full')]
    for v in keys:
        b=a[a.visit==v]
        count=0
        for r in b.itertuples(index=False):
            try:count+=int(extract(r.obs_id,r.Ae,r.An))
            except (requests.RequestException,AssertionError,ValueError) as e:
                print('miss',r.obs_id,type(e).__name__,str(e)[:140],flush=True)
        print('strip',v,count,len(b),flush=True)
if __name__=="__main__":run(sys.argv[1:])
