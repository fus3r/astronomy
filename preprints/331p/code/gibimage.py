"""Locate primary by its compact core. Search whole exposed field for co-moving sources."""
from gibget import *
from astropy.wcs import WCS
from scipy import ndimage as ndi
from scipy.interpolate import RectBivariateSpline
import warnings
def mad(a):
    return 1.4826*np.nanmedian(np.abs(a-np.nanmedian(a)))
def pull(id_):
    with fits.open(images/(id_+'_flc.fits')) as h:
        p=h[0].header
        w=WCS(h[1].header,h)
        im=h[1].data.astype(float)
        er=h[2].data.astype(float)
        good=(h[3].data==0)&np.isfinite(im)
        assert h[1].header['BUNIT']=='ELECTRONS'
        t=p['EXPTIME']
        ra,dec=p['RA_TARG'],p['DEC_TARG']
        x,y=w.all_world2pix([[ra,dec]],0)[0]
        vals=im[good]
        bg=np.nanmedian(vals)
        sd=mad(vals)
        return w,im-bg,er,good,dict(obs_id=id_,t=t,bg=bg,sd=sd,targetx=x,targety=y)
def gauss(x,y,dx=0.,dy=0.,s=1):
    return np.exp(-.5*((x-dx)**2+(y-dy)**2)/s**2)
def primary(z,good,meta,r=80):
    x0=int(np.rint(meta['targetx']));y0=int(np.rint(meta['targety']))
    z0=np.where(good,z,0.)
    h=ndi.gaussian_filter(np.minimum(z0[y0-r:y0+r,x0-r:x0+r],120.),1.16)
    j,i=np.where(h==ndi.maximum_filter(h,9))
    k=h[j,i].argsort()[::-1][:12]
    y,x=np.mgrid[-5:6,-5:6]
    choices=[]
    for ix,jy in zip(i[k]+x0-r,j[k]+y0-r):
        m=z0[jy+y,ix+x];ok=good[jy+y,ix+x]
        bg=np.median(m[(np.hypot(x,y)>4.)&ok])
        if not np.isfinite(bg):continue
        obs=m-bg
        def residual(p):
            x1,y1,s,a=p
            model=gauss(x,y,x1,y1,s)*a
            var=(meta['sd']**2+np.maximum(0,obs)+(.10*obs)**2)
            return ((obs-model)/var**.5)[ok]
        p0=[0.,0.,.85,1650.*meta['t']/280]
        fit=least_squares(residual,p0,loss='soft_l1',bounds=([-2.,-2.,.57,40.],[2.,2.,1.4,12000.]),max_nfev=80)
        dx,dy,s,a=fit.x
        rad=np.hypot(x-dx,y-dy)
        u=(rad<=3.35)&ok
        support=(obs>6.*meta['sd'])&(rad<2.8)&ok
        flux=obs[u].sum()
        tight=(rad<=2.4)&ok
        core=((abs(obs-a*gauss(x,y,dx,dy,s))>7*(meta['sd']**2+abs(obs)+(.10*obs)**2)**.5)&tight).sum()
        merit=support.sum()-2*core-abs(s-.87)*10
        choices.append(dict(px=ix+dx,py=jy+dy,width=s,peak=a,f3=flux,quality=merit,support=support.sum()))
    best=max(choices,key=lambda p:p['quality'])
    return best
def prime(visit,force=False):
    tr=pd.read_csv(root/'track.csv')
    tr=tr[tr.visit==visit]
    cache=root/(visit+'-prim.csv')
    known=pd.read_csv(cache).set_index('obs_id').to_dict('index') if cache.exists() and not force else {}
    rec=[]
    for id_ in tr.obs_id:
        if not (images/(id_+'_flc.fits')).exists():continue
        if id_ in known:
            rec.append(dict(obs_id=id_,**known[id_]))
            continue
        w,z,er,ok,m=pull(id_)
        b=primary(z,ok,m)
        en=w.all_pix2world([[b['px'],b['py']]],0)[0]
        rec.append(dict(**m,**b,ra=en[0],dec=en[1]))
    a=pd.DataFrame(rec)
    # A bright cosmic ray can win the single-frame score. Re-localize
    # outliers relative to the median position within their HST orbit.
    g=tr.merge(a,on='obs_id')
    a=a.set_index('obs_id')
    for key,u in g.groupby('group'):
        if len(u)<4:continue
        xa=u.px.median();ya=u.py.median()
        for row in u.itertuples(index=False):
            if np.hypot(row.px-xa,row.py-ya)<=3.:continue
            w,z,er,ok,m=pull(row.obs_id)
            b=primary(z,ok,m|dict(targetx=xa,targety=ya),r=9)
            en=w.all_pix2world([[b['px'],b['py']]],0)[0]
            print('Relocalized:',row.obs_id,row.px,row.py,b['px'],b['py'])
            for k,v in (b|dict(ra=en[0],dec=en[1])).items():a.loc[row.obs_id,k]=v
    a=a.reset_index()
    a.to_csv(cache,index=False)
    print(a[['obs_id','px','py','width','peak','f3','support','quality']].round(2).to_string(index=False),flush=True)
    return tr.merge(a,on='obs_id')
def grid(w,u,e,n):
    r,d=u.ra,u.dec
    X=w.all_world2pix(r+e/(3600.*np.cos(np.deg2rad(d))),d+n/3600.,0,tolerance=1.e-6)
    return X
def edge(visit):
    d=pd.read_csv(root/'track.csv').merge(pd.read_csv(root/(visit+'-prim.csv')),on='obs_id')
    a=[]
    for t in d.itertuples(index=False):
        w,z,er,ok,m=pull(t.obs_id)
        for label in ('BP','CB1','CB2'):
            e=t.BPe+(0 if label=='BP' else getattr(t,label+'e'))
            n=t.BPn+(0 if label=='BP' else getattr(t,label+'n'))
            x,y=grid(w,t,np.array([e]),np.array([n]));x=x[0];y=y[0]
            m=min(x,512-x,y,511-y)
            a.append(dict(obs_id=t.obs_id,group=t.group,label=label,x=x,y=y,margin=m,inside=m>=4))
    a=pd.DataFrame(a)
    a.to_csv(root/(visit+'-edge.csv'),index=False)
    print(a.groupby(['group','label'])[['margin','inside']].mean().round(1))
    return a
def resample(t,side=380,scale=.04):
    # Interpolate inverse WCS from a sparse grid. Check in disjoint subcells.
    w,z,er,ok,m=pull(t.obs_id)
    key=np.linspace(-side*scale,side*scale,45)
    f=np.arange(-side,side+1)*scale
    x,y=grid(w,t,*np.meshgrid(key,key))
    mid=.5*(key[1:]+key[:-1])
    check=grid(w,t,*np.meshgrid(mid,mid))
    out=[]
    for a,b in zip([y,x],check[::-1]):
        p=RectBivariateSpline(key,key,a,kx=3,ky=3)
        fp=np.abs(p(mid,mid)-b)
        inside=(b>0)&(b<511)
        assert np.percentile(fp[inside],99.99)<.04,np.percentile(fp[inside],[90,99,100])
        # Synthetic map in the frame translating with B.
        out.append(p(f+t.dn,f+t.de))
    def interp(m):
        return ndi.map_coordinates(np.asarray(m,float),out,order=1,mode='constant',cval=0.,prefilter=False)
    den=interp(ok)
    rem=interp(np.where(ok,z,0.))/np.maximum(.05,den)
    return np.where(den>.75,rem/t.t,np.nan).astype(np.float32)
def combine(a,d):
    sd=(d.sd/d.t).to_numpy()[:,None,None]
    t=d.t.to_numpy()[:,None,None]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        med=np.nanmedian(a,axis=0)
    var=sd**2+np.maximum(0.,med[None])/t+(.15*med[None])**2
    keep=np.isfinite(a)&(abs(a-med)<4.*np.sqrt(var))
    # sky variance for flux reconstruction
    den=np.sum(keep/sd**2,axis=0)
    nums=np.sum(np.where(keep,a,0.)/sd**2,axis=0)
    z=nums/np.maximum(den,1.e-5)
    ok=keep.sum(axis=0)>=int(np.ceil(len(a)*.5))
    return z,ok,den
def maps(visit):
    d=pd.read_csv(root/'track.csv').merge(pd.read_csv(root/(visit+'-prim.csv')),on='obs_id')
    assert len(d) in (14,28),(visit,len(d))
    d['de']=d.BPe-d.BPe.mean();d['dn']=d.BPn-d.BPn.mean()
    full=np.array([resample(t) for t in d.itertuples(index=False)])
    rows=[];pics={}
    for part in ('both','first','second'):
        k=len(d)//2
        q=slice(None) if part=='both' else slice(0,k) if part=='first' else slice(k,None)
        z,ok,den=combine(full[q],d.iloc[q])
        def filt(a,s):return ndi.gaussian_filter(a,s)
        sky=filt(ok*z,4.)/np.maximum(.2,filt(ok.astype(float),4.))
        val=filt((z-sky)*ok,1.05)
        cen=z.shape[0]//2
        y,x=np.indices(z.shape)
        e=.04*(x-cen);n=.04*(y-cen)
        good=ok&(filt(ok.astype(float),1.05)>.90)
        r=np.hypot(e,n);b=np.hypot(e-d.BPe.mean(),n-d.BPn.mean())
        ref=good&(b<3.0)&(b>.1)
        sn=(val-np.median(val[ref]))/mad(val[ref])
        for sign in [1,-1]:
            j,i=np.where((sign*sn==ndi.maximum_filter(sign*sn,7))&good&(r>.45)&(sign*sn>=3.0))
            order=np.argsort(-sign*sn[j,i])
            for iy,ix in zip(j[order],i[order]):
                rows.append(dict(part=part,sign=sign,x=ix,y=iy,e=e[iy,ix],n=n[iy,ix],sn=sn[iy,ix],r=r[iy,ix],db=b[iy,ix]))
        pics[part]=z;pics[part+'_sn']=sn;pics[part+'_ok']=good
        print(visit,part,'sd',mad(val[ref]),'valid',good.sum(),flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(root/(visit+'-peaks.csv'),index=False)
    np.savez_compressed(root/(visit+'-map.npz'),**pics)
    print(a[(a.part=='both')&(a.sign==1)].head(12).round(3).to_string(index=False))
    print(a[(a.db<2)&(a.sign==1)&(a.sn>3.5)].round(3).to_string(index=False))
if __name__=="__main__":
    for key in sys.argv[1:]:
        visit='if6w0'+key[-1]
        if key.startswith("prime"):prime(visit)
        if key.startswith("edge"):edge(visit)
        if key.startswith("map"):maps(visit)
