"""Native-image astrometry of the candidates found by the whole-field search."""
from gibimage import *
from dataclasses import dataclass
def shape(x,y,w,wing=.32):
    return ((1.-wing)*gauss(x,y,s=w)/w**2+wing*gauss(x,y,s=2.3*w)/(2.3*w)**2)/(np.pi*2.)
def core(w,z,ok,t):
    y,x=np.mgrid[-7:8,-7:8]
    i=int(round(t.px));j=int(round(t.py))
    raw=z[y+j,x+i]
    good=ok[y+j,x+i]&(x**2+y**2<42.)
    def res(p):
        a,b,s,f,bg=p
        u=f*shape(x-a,y-b,s)
        return ((raw-u-bg)/np.sqrt(t.sd**2+np.maximum(0.,raw)+(.058*raw)**2))[good]
    fit=least_squares(res,[t.px-i,t.py-j,.78,np.clip(t.f3,1200.,50000.),0.],
                      bounds=([-1.5,-1.5,.51,500.,-100.],[1.5,1.5,1.35,1.2e5,100.]),loss='soft_l1',f_scale=1.8)
    a,b,s,f,bg=fit.x
    ra,dec=w.all_pix2world([[i+a,j+b]],0)[0]
    return dict(cx=i+a,cy=j+b,ra=ra,dec=dec,s=s,flux=f/t.t,base=bg,chi=2.*fit.cost/good.sum())
@dataclass
class Frame:
    info: object
    w: WCS
    z: np.ndarray
    ok: np.ndarray
    er: np.ndarray
    def sky(self,offsets):
        v=np.atleast_2d(offsets)
        q=self.info
        return np.array(grid(self.w,q,v[:,0]+q.de,v[:,1]+q.dn)).T
def read(visit):
    d=pd.read_csv(root/'track.csv').merge(pd.read_csv(root/(visit+'-prim.csv')),on='obs_id')
    d['de']=d.BPe-d.BPe.mean();d['dn']=d.BPn-d.BPn.mean()
    rows=[];items=[]
    for t in d.itertuples(index=False):
        w,z,er,ok,m=pull(t.obs_id)
        s=core(w,z,ok,t)
        rows.append(t._asdict()|s)
        items.append((w,z,ok,er))
    d=pd.DataFrame(rows)
    d.to_csv(root/(visit+'-cores.csv'),index=False)
    return d,[Frame(u,*v) for u,v in zip(d.itertuples(index=False),items)]
def choices(visit):
    a=pd.read_csv(root/(visit+'-peaks.csv'))
    b=pd.read_csv(root/'track.csv')
    b=b[b.visit==visit]
    bp=b[['BPe','BPn']].mean().to_numpy()
    a=a[(a.part=='both')&(a.sign==1)&(a.sn>5.)].copy()
    a['beam']=(a.n-bp[1]-bp[1]/bp[0]*(a.e-bp[0]))/(1.+(bp[1]/bp[0])**2)**.5
    a['mark']=''
    a.loc[a.db<.35,'mark']='B'
    if (a.mark=='B').sum()==1:
        s=a[a.mark=='B'].iloc[0]
        lo,hi=(.45,1.35) if visit.endswith('1') else (.60,1.8)
        a.loc[(s.e-a.e).between(lo,hi)&(abs(a.beam-s.beam)<.25),'mark']='C'
    a.to_csv(root/(visit+'-detections.csv'),index=False)
    print(a[['mark','e','n','sn','db','beam']].head(15).round(3).to_string(index=False),flush=True)
    return a
def pull_at(frames,cen,R=6):
    y,x=np.mgrid[-R:R+1,-R:R+1]
    raw=[];ok=[];ix=[];iy=[];A=[]
    for v in frames:
        p=v.sky(np.array(cen)+np.array([[0.,0.],[.001,0.],[0.,.001]]))
        i,j=np.rint(p[0]).astype(int)
        yy=np.clip(j+y,0,v.z.shape[0]-1)
        xx=np.clip(i+x,0,v.z.shape[1]-1)
        raw.append(v.z[yy,xx])
        ok.append(v.ok[yy,xx]&(yy==j+y)&(xx==i+x))
        ix.append(x+i-p[0,0]);iy.append(y+j-p[0,1])
        A.append(p[1:]-p[0])
    d=pd.DataFrame([v.info._asdict() for v in frames])
    return dict(x=np.array(ix),y=np.array(iy),A=np.array(A),z=np.array(raw),ok=np.array(ok),sd=d.sd.to_numpy(),
                t=d.t.to_numpy(),s=d.s.to_numpy(),cen=np.asarray(cen),coreflux=d.flux.to_numpy())
def trim(p,k):
    return {f:(v if f=='cen' else v[k]) for f,v in p.items()}
def fit(p,init=None,style=0):
    x,y,z,ok=p['x'],p['y'],p['z'],p['ok']
    usable=ok&(x**2+y**2<=5.4**2)
    outer=ok&(x**2+y**2>=4.8**2)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        sky=np.nanmedian(np.where(outer,z,np.nan),axis=(1,2))
    sky=np.nan_to_num(sky)
    t=p['t'][:,None,None]
    sd=p['sd'][:,None,None]
    w=p['s'][:,None,None] if style!=1 else np.full(t.shape,.96)
    wing=.32 if style!=1 else .0
    if style==2:sky=0.*sky
    u=z-sky[:,None,None]
    def residual(q):
        de,dn,rate,b=q
        dx,dy=(p['A'].transpose(0,2,1)@q[:2]).T
        a=shape(x-dx[:,None,None],y-dy[:,None,None],w,wing)
        model=t*rate*a
        # empirical sky dispersion plus photon noise floor fixed for fitting
        return ((u-model-b)/err)[usable]
    if init is None:init=[0.,0.,.28,0.]
    err=np.sqrt(sd**2+np.clip(init[2],.06,2.)*t*shape(x,y,w,wing))
    method='soft_l1' if style!=3 else 'cauchy'
    q=least_squares(residual,init,loss=method,f_scale=2.,bounds=([-63.,-63.,-.8,-10.],[63.,63.,8.,10.]),
                    x_scale=[10.,10.,.15,1.],ftol=1.e-8,xtol=1.e-8)
    de,dn,f,b=q.x
    e,n=p['cen']+.001*q.x[:2]
    C=np.linalg.pinv(q.jac.T@q.jac)
    se,sn,sf,_=np.sqrt(np.diag(C))
    return dict(e=e,n=n,flux=f,sf=sf,snr=f/sf,dm=-2.5*np.log10(max(1.e-4,f)/np.median(p['coreflux'])),
                se=se,sn=sn,cov=C[0,1],shift=np.hypot(de,dn),sky=b,cost=q.cost)
def measure(visit):
    a=choices(visit)
    d,h=read(visit)
    assert len(d) in (14,28)
    k=len(d)//2
    print(d.groupby('group').agg(n=('obs_id','size'),x=('cx','mean'),y=('cy','mean'),s=('s','mean'),light=('flux','mean'),dev=('chi','max')).round(3))
    rows=[]
    for t in a[a.mark!=''].itertuples(index=False):
        p=pull_at(h,[t.e,t.n])
        np.savez_compressed(root/(visit+'-'+t.mark+'-native.npz'),**p)
        for part,ids in [('both',slice(None)),('first',slice(None,k)),('second',slice(k,None)),
                         *[(str(g),d.group.to_numpy()==g) for g in d.group.unique()]]:
            pp=trim(p,ids)
            for style in range(4):
                z=fit(pp,style=style)
                rows.append(dict(mark=t.mark,part=part,style=style,**z))
    if not rows:return
    q=pd.DataFrame(rows)
    q.to_csv(root/(visit+'-measured.csv'),index=False)
    print(q[q['style']==0][['mark','part','e','n','flux','snr','dm','se','sn','shift']].round(4).to_string(index=False))
if __name__=="__main__":
    for key in sys.argv[1:]:measure(key)
