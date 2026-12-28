"""Stack the strips of one visit on the primary and list point sources along the trail.
July 2018 (idnt54, idnt55) stays closed: this file refuses to open it. usage: gibseek.py VISIT..."""
import sys,json
from concurrent.futures import ProcessPoolExecutor
from gibstrip import *
from scipy import ndimage as ndi
CLOSED=('idnt54','idnt55');SC=.02;HALF=1.6
def load(visit):
    assert visit not in CLOSED,'closed until the predictions are saved'
    d=pd.read_csv(root/'per-frame.csv');d=d[(d.visit==visit)&(d.model=='direct')&(d.which=='full')]
    return d[[(folder/(t+'.npz')).exists() for t in d.obs_id]].reset_index(drop=True)
def frame(tag,ux,uy,L0,L1):
    """One exposure on a grid along (s) and across (p) the direction of A, both in arcsec from the primary."""
    a,dq,x,y,e,n=readstrip(tag);good=(dq&~(64|2048|8192|4096|2|1024))==0
    good&=np.isfinite(a)
    with np.errstate(all='ignore'):
        b=np.median(a[good]);sd=1.4826*np.median(abs(a[good]-b))
    # cosmic rays and hot pixels: sharp pixels far above the local median
    m=ndi.median_filter(np.where(good,a,b),size=3);good&=~((a-m)>6*np.sqrt(sd**2+np.clip(m-b,0,None)))
    s=e*ux+n*uy;p=-e*uy+n*ux
    # local affine map from (s,p) to array indices, refined on the exact coordinates
    ny,nx=a.shape;yy,xx=np.mgrid[0:ny:12,0:nx:12];S=s[::12,::12].ravel();Q=p[::12,::12].ravel()
    A=np.column_stack([np.ones_like(S),S,Q,S*S,S*Q,Q*Q]);cx=np.linalg.lstsq(A,xx.ravel(),rcond=None)[0];cy=np.linalg.lstsq(A,yy.ravel(),rcond=None)[0]
    sg=np.arange(L0,L1,SC);pg=np.arange(-HALF,HALF+SC/2,SC);G,H=np.meshgrid(sg,pg);B=np.stack([np.ones_like(G),G,H,G*G,G*H,H*H]);X=np.tensordot(cx,B,1);Y=np.tensordot(cy,B,1)
    g=good.astype(float);w=ndi.map_coordinates(g,[Y,X],order=1,cval=0.);z=ndi.map_coordinates(np.where(good,a-b,0.),[Y,X],order=1,cval=0.)
    return np.where(w>.6,z/np.maximum(w,.05),np.nan).astype('f4'),sd
def clip(F,sd):
    with np.errstate(all='ignore'):
        for k in range(3):
            m=np.nanmedian(F,axis=0);r=F-m;bad=abs(r)>3.5*np.sqrt(np.array(sd)[:,None,None]**2+np.clip(m,0,None));F=np.where(bad,np.nan,F)
        n=np.isfinite(F).sum(0);w=1/np.array(sd)[:,None,None]**2;W=np.where(np.isfinite(F),w,0.)
        return np.where(n>=max(2,.35*len(F)),np.nansum(np.where(np.isfinite(F),F,0)*W,0)/np.maximum(W.sum(0),1e-12),np.nan)
def snr(m):
    ok=np.isfinite(m);z=np.where(ok,m,0.);f=lambda a,s:ndi.gaussian_filter(a,s)
    bg=f(z,(12,20))/np.maximum(.2,f(ok*1.,(12,20)));d=np.where(ok,m-bg,0.);v=f(d,2.1)/np.maximum(.3,f(ok*1.,2.1));good=ok&(f(ok*1.,2.1)>.85)
    # noise from the edges of the strip at the same distance, away from the trail
    q=np.full(m.shape[1],np.nan);h=m.shape[0]//2;edge=np.r_[0:h-30,h+30:m.shape[0]]
    for i in range(0,m.shape[1],50):
        a=slice(max(0,i-150),i+200);t=v[edge][:,a][good[edge][:,a]];q[i:i+50]=1.4826*np.median(abs(t-np.median(t))) if len(t)>300 else np.nan
    return np.where(good,v/q[None,:],np.nan)
def peaks(z,lim):
    f=np.nan_to_num(z,nan=-99);j,i=np.where((f==ndi.maximum_filter(f,9))&(f>lim));return j,i
def fine(z,j,i):
    # Sub-cell position from a parabola through the peak of the smoothed map.
    a,b=np.zeros(len(j)),np.zeros(len(i))
    for k,(y,x) in enumerate(zip(j,i)):
        if 0<y<z.shape[0]-1 and 0<x<z.shape[1]-1:
            for c,(l,m,r) in ((0,(z[y-1,x],z[y,x],z[y+1,x])),(1,(z[y,x-1],z[y,x],z[y,x+1]))):
                w=l-2*m+r;t=.5*(l-r)/w if np.isfinite(w) and w<0 else 0.
                (a if c==0 else b)[k]=np.clip(t,-.5,.5)
    return j+a,i+b
def visit(v):
    d=load(v);Ae,An=d.Ae.mean(),d.An.mean();L=np.hypot(Ae,An);ux,uy=Ae/L,An/L
    out=[frame(t,ux,uy,-.85*L,1.95*L) for t in d.obs_id];F=np.array([o[0] for o in out]);sd=[o[1] for o in out]
    m=clip(F,sd);z=snr(m);h=[snr(clip(F[k::2],sd[k::2])) for k in (0,1)];j,i=peaks(z,4.);sg=-.85*L+SC*np.arange(z.shape[1]);pg=-HALF+SC*np.arange(z.shape[0])
    jj,ii=fine(z,j,i);S=sg[0]+SC*ii;Q=pg[0]+SC*jj
    q=pd.DataFrame(dict(visit=v,jd=d.jd.mean(),L=L,s=S,p=Q,f=S/L,sn=z[j,i]))
    for k in (0,1):q['h'+str(k)]=[np.nanmax(h[k][max(0,a-2):a+3,max(0,b-2):b+3]) if np.isfinite(h[k][max(0,a-2):a+3,max(0,b-2):b+3]).any() else np.nan for a,b in zip(j,i)]
    q['e']=q.s*ux-q.p*uy;q['n']=q.s*uy+q.p*ux
    known={k:((d[k+'e'].mean()*ux+d[k+'n'].mean()*uy),(-d[k+'e'].mean()*uy+d[k+'n'].mean()*ux)) for k in 'ABC'};q['id']=''
    for k,(a,b) in known.items():
        r=np.hypot(q.s-a,q.p-b);q.loc[(r<.25)&(r==r.min()),'id']=k
    q.loc[np.hypot(q.s,q.p)<.3,'id']='P';np.savez_compressed(root/f'seek-{v}.npz',m=m.astype('f4'),z=z.astype('f4'),s0=sg[0],L=L,u=[ux,uy]);return q.sort_values('sn',ascending=False),len(d),known
if __name__=="__main__":
    V=sys.argv[1:]
    with ProcessPoolExecutor(min(4,len(V))) as ex:r=list(ex.map(visit,V))
    a=pd.concat([x[0] for x in r]);[x[0].to_csv(root/f'seek-peaks-{v}.csv',index=False) for x,v in zip(r,V)]
    for (q,n,known),v in zip(r,V):
        g=q[(q.sn>5)&(q.h0>2.5)&(q.h1>2.5)];print(v,'frames',n,'peaks>4:',len(q),'good',len(g),'known',{k:(round(x,2),round(y,2)) for k,(x,y) in known.items()});print(g.sort_values('s')[['s','p','f','sn','h0','h1','id']].round(3).to_string(index=False))
