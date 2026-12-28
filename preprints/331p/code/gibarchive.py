"""Direct relative astrometry from the older HST SCI and DQ cutouts."""
from gibnative import *
from gibfit import Geometry,published,day,obs
from gibold import plans,stamps
from scipy.interpolate import RectBivariateSpline
def origin(f,style=0):
    # Origin on asteroid, no absolute plate fit. Use the same exposure for all bodies.
    z=f['PSCI'].astype(float);ok=f['PDQ']==0
    v,u=np.indices(z.shape)
    sky=np.median(z[ok]);sig=mad(z[ok])
    x0=float(f['px']-f['Pxy'][0]);y0=float(f['py']-f['Pxy'][1])
    i=(abs(v-y0)<=7)&(abs(u-x0)<=7)&ok
    y=v[i]-y0;x=u[i]-x0
    data=z[i]-sky
    er=np.sqrt(sig**2+np.maximum(0,data)+(.08*data)**2)
    def cost(p):
        a,b,s,h,bg=p
        if style==1:m=gauss(x-a,y-b,s=s)/(np.pi*2*s*s)
        elif style==2:m=1.5/(np.pi*s*s)*(1.+((x-a)**2+(y-b)**2)/s**2)**(-2.5)
        else:m=shape(x-a,y-b,s)
        return (data-h*m-bg)/er
    init=[0,0,(1.28 if style==2 else .83),np.clip(data[(x*x+y*y)<14].sum(),2000.,80000.),0.]
    b=least_squares(cost,init,bounds=([-3.,-3.,.52,500.,-100.],[3.,3.,2.2,1.8e5,100.]),x_scale=[.3,.3,.2,2.e4,4.],loss='soft_l1',f_scale=2.)
    a,c,s,h,back=b.x
    en=[ndi.map_coordinates(f['P'+k],[[y0+c],[x0+a]],order=3)[0] for k in ('e','n')]
    return dict(pe=en[0],pn=en[1],x=a+float(f['px']),y=c+float(f['py']),s=s,rate=h/float(f['t']),back=back,sig=sig,fit=2*b.cost/len(data))
def readold(rows,style=0):
    records=[];p=[]
    for t in rows.itertuples(index=False):
        with np.load(stamps/(t.obs_id+'.npz')) as f:
            m=origin(f,style)
            z=f['FSCI'].astype(float)
            ok=(f['FDQ']==0)&np.isfinite(z)
            bg=np.median(z[ok])
            sd=mad(z[ok])
            records.append(t._asdict()|m|dict(bg=bg,sd=sd,t=float(f['t']),merit=float(f['merit'])))
            e=f['Fe'].astype(float)-m['pe']
            n=f['Fn'].astype(float)-m['pn']
            p.append((e,n,z-bg,ok))
    d=pd.DataFrame(records)
    return d,[np.array(x) for x in zip(*p)]
def patch(d,fields,center,mark,r=6):
    e,n,z,ok=fields
    u0=d[['east','north']].to_numpy()
    want=center+u0-u0.mean(axis=0)
    if mark=='B':want=center+d[['BPe','BPn']].to_numpy()-d[['BPe','BPn']].mean().to_numpy()
    h=(e-want[:,0,None,None])**2+(n-want[:,1,None,None])**2
    j,i=np.unravel_index(h.reshape(len(z),-1).argmin(axis=1),h.shape[1:])
    assert min(i.min(),j.min(),z.shape[1]-1-j.max(),z.shape[2]-1-i.max())>=r
    L=np.arange(len(z))
    v,u=np.mgrid[-r:r+1,-r:r+1]
    sub=(L[:,None,None],j[:,None,None]+v,i[:,None,None]+u)
    J=lambda a:np.column_stack([a[L,j,i+1]-a[L,j,i-1],a[L,j+1,i]-a[L,j-1,i]])*.5
    inv=np.linalg.inv(np.stack([J(e),J(n)],axis=1))
    w=np.stack([e[sub]-want[:,0,None,None],n[sub]-want[:,1,None,None]],axis=1)
    x,y=np.einsum("mij,mjkl->imkl",inv,w)
    return dict(x=x,y=y,A=inv.transpose(0,2,1)*.001,z=z[sub],ok=ok[sub],cen=np.array(center),
                sd=d.sd.to_numpy(),s=d.s.to_numpy(),t=d.t.to_numpy(),coreflux=d.rate.to_numpy())
def measured_old(d,fields,mark,mode=0):
    cen=d[['BPe','BPn']].mean().to_numpy()
    if mark=='C':cen=2.*d[['east','north']].mean().to_numpy()-cen
    p=patch(d,fields,cen,mark)
    q=fit(p,style=mode)
    a=patch(d,fields,[q['e'],q['n']],mark)
    t=fit(a,style=mode)
    return t,a
def sources(visit,allrows=None):
    if allrows is None:allrows=plans()
    d=allrows[(allrows.visit==visit)&~allrows.gsfail]
    fields=['visit','obs_id','orbit','jd','BPe','BPn','east','north']
    good=[(stamps/(x+'.npz')).exists() for x in d.obs_id]
    return d.loc[good,fields].reset_index(drop=True)
def summary(d,h):
    parts=[('all',np.ones(len(d),bool))]+[(str(k),d.orbit.to_numpy()==k) for k in d.orbit.unique()]
    out=[]
    for group,sel in parts:
        dt=d[sel];n=len(dt)
        fields=[z[sel] for z in h]
        for style in range(4):
            rec=dict(visit=d.visit.iloc[0],group=group,n=n,jd=np.average(dt.jd,weights=(dt.t/dt.sd)**2),method=style)
            for k in ['B','C']:
                q,p=measured_old(dt,fields,k,style)
                rec.update({k+f:v for f,v in q.items()})
            rec.update(e=rec['Ce']-rec['Be'],nord=rec['Cn']-rec['Bn'])
            out.append(rec)
    return pd.DataFrame(out)
def run(keys):
    a=plans()
    rows=[];pg=[]
    for visit in keys:
        d0=sources(visit,a)
        if not len(d0):continue
        d,h=readold(d0)
        pg.append(d)
        print(d[['obs_id','orbit','x','y','s','rate','fit']].round(2).to_string(index=False),flush=True)
        s=summary(d,h)
        rows.append(s)
        print(s[s.method==0][['visit','group','n','Be','Bn','Bsnr','Ce','Cn','Csnr','e','nord']].round(4).to_string(index=False),flush=True)
        s.to_csv(root/(visit+'-reduction.csv'),index=False)
        d.to_csv(root/(visit+'-core.csv'),index=False)
    return pd.concat(rows),pd.concat(pg)
if __name__=="__main__":run(sys.argv[1:] or plans().visit.unique())
