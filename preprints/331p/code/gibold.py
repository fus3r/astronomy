"""Acquire small, WCS-calibrated SCI and DQ crops of the primary and B+C."""
from gibpast import *
from gibfit import Geometry,published,day
def peak(z,dq):
    a=z.astype(float);g=dq==0;bg=np.median(a[g])
    h=ndi.gaussian_filter(np.where(g,np.clip(a-bg,-20,125),0.),1.8)
    j,i=np.unravel_index(h.argmax(),h.shape)
    return np.array([i,j]),h[j,i]
def center(tag):
    pf=stamps/(tag+'-pilot.npz')
    t=np.load(pf)
    p,v=peak(t['SCI'],t['DQ'])
    return p+t['xy']-np.array([t['x'],t['y']]),v
def plans():
    d=inventory()
    g=Geometry()
    o=g.observer(d.jd)
    def off(k):
        dt,shift,v=published[k]
        return g.offset(o,day(dt)+shift,v)
    b=off('BP')
    cen=b+.25*(off('CB1')+off('CB2'))
    d[['BPe','BPn']]=b
    d[['east','north']]=cen
    d['pilot']=d.visit.map(d.groupby('visit').obs_id.first())
    d['gsfail']=d.orbit.map(pd.read_csv(root/'orbitheaders.csv').assign(orbit=lambda z:z.obs_id.map(d.set_index('obs_id').orbit)).set_index('orbit').status.fillna('').str.contains('GSFAIL'))
    assert d.gsfail.notna().all()
    d["orbit"]=(d.jd.diff()>.03).cumsum()
    return d
def astrometric(z,w,r0,d0):
    y,x=np.indices(z['SCI'].shape)
    r,d=w.all_pix2world(x+z['xy'][0],y+z['xy'][1],0)
    z['e']=np.asarray((r-r0)*(3600.*np.cos(np.deg2rad(d0))),np.float32)
    z['n']=np.asarray((d-d0)*3600.,np.float32)
    return z
def cut(u):
    tag=u.obs_id
    target=stamps/(tag+'.npz')
    if target.exists():return True
    p,v,ranges=rawhd(tag)
    if v is None:
        print(tag,p.get('QUALITY',''),flush=True)
        return False
    w,x,y=v
    (dx,dy),sn=center(u.pilot)
    if tag==u.pilot:
        pf=stamps/(tag+'-pilot.npz')
        with np.load(pf) as z:
            p0={key:z[key] for key in ('SCI','DQ','xy')}
    else:p0=section(tag,ranges,x+dx,y+dy,50,24)
    pos,merit=peak(p0['SCI'],p0['DQ'])
    x1,y1=p0['xy']+pos
    if np.hypot(x1-x-dx,y1-y-dy)>19 or merit<45.:
        print('inspect',tag,np.round([x1-x,y1-y,dx,dy,merit],2),flush=True)
        x1,y1=x+dx,y+dy
    r0,d0=w.all_pix2world([[x1,y1]],0)[0]
    xb,yb=w.all_world2pix([[r0+u.east/(3600.*np.cos(np.deg2rad(d0))),d0+u.north/3600.]],0)[0]
    bc=section(tag,ranges,xb,yb,57,42)
    a=dict(t=p['EXPTIME'],jd=(p['EXPSTART']+p['EXPEND'])/2.+2400000.5,
        ra=r0,dec=d0,px=x1,py=y1,xc=x,yc=y,chip=ranges['SCI'][0]['CCDCHIP'],merit=merit,obs_id=tag)
    for k,j in [('P',p0),('F',bc)]:
        a.update({k+f:arr for f,arr in astrometric(j,w,r0,d0).items()})
    np.savez_compressed(target,**a)
    print(tag,np.round([x1-x,y1-y,merit,xb,yb],2),flush=True)
    return True
def run(seq):
    a=plans()
    for visit in seq:
        q=a[(a.visit==visit)&~a.gsfail].copy()
        print(visit,len(q),flush=True)
        if not len(q):continue
        tag=q.pilot.iloc[0]
        if not (stamps/(tag+'-pilot.npz')).exists():
            print('waiting for primary lookup',tag,flush=True)
            continue
        r=[]
        for t in q.itertuples(index=False):
            try:r.append(cut(t))
            except (requests.RequestException,AssertionError,ValueError) as e:
                print('miss',t.obs_id,type(e).__name__,str(e)[:180],flush=True);r.append(False)
        print('complete',visit,sum(r),len(r),flush=True)
if __name__=="__main__":
    run(sys.argv[1:] or plans().visit.unique())
