"""Run the frozen February 2016 check, then apply to other 331P visits for comparison."""
from gibarchive import *
from pathlib import Path
def cuts(visit,style=0,hots=True):
    t=pd.read_csv(root/'per-frame.csv')
    pred=t[(t.visit==visit)&(t.model=='direct')&(t.which=='full')][['obs_id','Be','Bn','Ce','Cn']]
    raw=sources(visit).merge(pred,how='outer',on='obs_id',validate='one_to_one')
    assert raw.notna().all().all(),f'incomplete {visit}'
    d,f=readold(raw,style)
    d[['BPe','BPn','east','north']]=d[['Be','Bn','Ce','Cn']].to_numpy()
    ex=d[['Be','Bn']].to_numpy()
    e,n,z,ok=f
    if hots:
        nums=[]
        for tag in d.obs_id:
            with np.load(stamps/(tag+'.npz')) as file:
                x,y=file['Fxy']
                nums.append(int(x+y*8192+file['chip']*8192**2))
        v,u=np.indices(z.shape[1:])
        addr=np.asarray(nums)[:,None,None]+8192*v+u
        rr=ndi.median_filter(np.where(ok,z,0.),size=(1,3,3))
        diff=(z-rr)/np.sqrt(d.sd.to_numpy()[:,None,None]**2+np.clip(rr,0.,None))
        out=ok&(np.abs(diff)>6.0)
        which,count=np.unique(addr[out],return_counts=True)
        stuck=which[count>=3]
        remove=np.isin(addr,stuck)
        ok&=~remove
        d['removed']=remove.sum(axis=(1,2))
    else:d['removed']=0
    return d,f
def warp(ef,nf,u,v):
    # Approximate inverse, then refine once on the precomputed WCS grid.
    h,w=ef.shape
    x=w//2;y=h//2
    J=np.stack([[(f[y,-1]-f[y,0])/(w-1),(f[-1,x]-f[0,x])/(h-1)] for f in (ef,nf)])
    inv=np.linalg.inv(J)
    def step(e,n):return np.einsum('ij,jkl->ikl',inv,np.stack([e,n]))
    a,b=step(u-ef[y,x],v-nf[y,x]);a+=x;b+=y
    ker=lambda t:ndi.map_coordinates(t,[b,a],mode='nearest',order=1,prefilter=False)
    da,db=step(u-ker(ef),v-ker(nf))
    valid=(a>=0)&(a<=w-1)&(b>=0)&(b<=h-1)
    return [b+np.where(valid,db,0.),a+np.where(valid,da,0.)]
def field(d,f,scale=.020,R=65):
    e,n,z,ok=f
    w=d[['Be','Bn','Ce','Cn']].to_numpy().reshape(len(d),2,2)
    c=w.mean(axis=(0,1))
    v,u=np.mgrid[-R:R+1,-R:R+1]*scale
    fm=[]
    for i,(a,b) in enumerate(w.mean(axis=1)):
        coords=warp(e[i],n[i],u+a,v+b)
        app=lambda a:ndi.map_coordinates(a.astype(float),coords,mode='constant',order=1,cval=0.,prefilter=False)
        rel=app(ok[i])
        fm.append(np.where(rel>.75,app(z[i]*ok[i])/np.maximum(.05,rel)/d.t.iloc[i],np.nan))
    return np.array(fm),w.mean(axis=0),u+c[0],v+c[1]
def peaks(stack,d,pred,e,n,scale=.020):
    y,g,wt=combine(stack,d)
    f=lambda h,w:ndi.gaussian_filter(h,.04*w/scale)
    back=f(g*y,4.)/np.maximum(.2,f(g.astype(float),4.))
    val=f((y-back)*g,1.05)
    good=g&(f(g.astype(float),1.05)>.90)
    radius=np.hypot(e[None]-pred[:,0,None,None],n[None]-pred[:,1,None,None])
    ref=good&(radius.min(axis=0)>.14)
    rms=mad(val[ref]);sn=(val-np.median(val[ref]))/rms
    j,i=np.where((sn==ndi.maximum_filter(sn,2*int(np.round(.10/scale))+1))&good)
    idx=np.argsort(-sn[j,i]);j=j[idx];i=i[idx]
    out=pd.DataFrame(dict(e=e[j,i],n=n[j,i],sn=sn[j,i],db=radius[0,j,i],dc=radius[1,j,i]))
    return out,dict(map=y,sn=sn,good=good,rms=rms)
def onevisit(d,f,save=True,selstyle=0):
    m=len(d)//2
    a,p,e,n=field(d,f)
    q=[];allpeaks=[];parts=dict(p=p,e=e,n=n)
    for part,k in [('all',slice(None)),('first',slice(None,m)),('second',slice(m,None))]:
        l,v=peaks(a[k],d.iloc[k],p,e,n)
        allpeaks.append(l.assign(part=part))
        parts.update({part+'_'+key:t for key,t in v.items()})
        for i,key in enumerate(('B','C')):
            sub=l[(abs(l.e-p[i,0])<=.15)&(abs(l.n-p[i,1])<=.15)]
            if not len(sub):continue
            t=sub.iloc[0]
            fs=[h[k] for h in f]
            w=patch(d.iloc[k],fs,[t.e,t.n],key)
            v=fit(w,style=selstyle)
            w=patch(d.iloc[k],fs,[v['e'],v['n']],key)
            v=fit(w,style=selstyle)
            delta=np.array([v['e'],v['n']])-p[i]
            q.append(dict(part=part,mark=key,pk=t.sn,ep=t.e,npk=t.n,dpeak=np.hypot(t.e-p[i,0],t.n-p[i,1]),de=delta[0],dn=delta[1],dr=np.linalg.norm(delta),**v))
    out=pd.DataFrame(q)
    if save:
        stem=d.visit.iloc[0]+'-test'
        np.savez_compressed(root/(stem+'.npz'),**parts)
        results=pd.concat(allpeaks,ignore_index=True)
        results.to_csv(root/(stem+'-peaks.csv'),index=False)
        out.to_csv(root/(stem+'-fits.csv'),index=False)
        d.to_csv(root/(stem+'-centers.csv'),index=False)
        print(d.visit.iloc[0],len(d),d.removed.sum(),'removed',flush=True)
        print(results[(results.part=='all')&(results.sn>3)].head(15).round(4).to_string(index=False),flush=True)
        print(out[['part','mark','pk','dpeak','de','dn','dr','e','n','snr','flux','se','sn']].round(5).to_string(index=False),flush=True)
    return out
def runvisit(visit,extra=False):
    a=onevisit(*cuts(visit))
    if extra:
        q=[a.assign(method=0)]
        for st,hots,fitstyle,num in [(1,True,0,1),(2,True,0,2),(0,False,0,3),(0,True,1,4),(0,True,2,5),(0,True,3,6)]:
            q.append(onevisit(*cuts(visit,st,hots),save=False,selstyle=fitstyle).assign(method=num))
        pd.concat(q).to_csv(root/(visit+'-test-variants.csv'),index=False)
    return a
if __name__=="__main__":
    for key in sys.argv[1:]:
        if key!='extra':runvisit(key,'extra' in sys.argv)
