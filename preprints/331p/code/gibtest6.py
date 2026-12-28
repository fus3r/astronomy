"""Addendum: the frozen test of gibtest.py with the sixth body (E = K) added. Look for the linked fragments at their predicted places in visits that were not used to link them.
Runs only when the plan is frozen. usage: gibtest.py NAME VISIT [VISIT...]   e.g. gibtest.py july idnt54 idnt55"""
import hashlib
import gibseek
from gibchain import *
PLAN=Path('plans');RAD=.08;KNOWN=['A','B','C'];FRAG=['F1','F2','F3','F4','F5','F6']
def frozen():
    for l in (PLAN/'gibbs-links-6.sha256').read_text().split('\n'):
        if l.strip():
            h,f=l.split(None,1);assert hashlib.sha256(Path(f.strip()).read_bytes()).hexdigest()==h,f
def sample(f,e,n,off):
    ux,uy=f['u'];s=e*ux+n*uy+off[:,0];p=-e*uy+n*ux+off[:,1];x=(s-float(f['s0']))/SC;y=(p+HALF)/SC;return ndi.map_coordinates(np.nan_to_num(f['z'],nan=-9),[y,x],order=1,cval=-9)
def best(maps,places,off):
    z=sum(sample(f,e,n,off) for f,(e,n) in zip(maps,places))/np.sqrt(len(maps));k=int(np.argmax(z));return z[k],off[k]
def main(name,visits,check=True):
    if check:frozen();gibseek.CLOSED=()
    for v in visits:
        if not (root/f'seek-{v}.npz').exists():q,n,_=gibseek.visit(v);q.to_csv(root/f'seek-peaks-{v}.csv',index=False);print(v,'frames',n)
    maps=[dict(np.load(root/f'seek-{v}.npz')) for v in visits];P=pd.concat([pd.read_csv(root/'track-predictions.csv'),pd.read_csv(root/'track-predictions-6.csv')]);pr=lambda k:[tuple(P[(P.fragment==k)&(P.visit==v)][['e','n']].iloc[0]) for v in visits]
    a=np.arange(-4,5)*SC;off=np.array([(x,y) for x in a for y in a if np.hypot(x,y)<=RAD+1e-9]);L=float(maps[0]['L']);ux,uy=maps[0]['u'];rng=np.random.default_rng(73);busy=np.array([(lambda e,n:(e*ux+n*uy,-e*uy+n*ux))(*pr(k)[0]) for k in KNOWN+FRAG]);null=[]
    while len(null)<3000:
        s=rng.uniform(-.8,1.8)*L;p=rng.uniform(-.9,.9)
        if abs(s)<1.5 or (np.hypot(busy[:,0]-s,busy[:,1]-p)<.4).any():continue
        t=best(maps,[(s*f['u'][0]-p*f['u'][1],s*f['u'][1]+p*f['u'][0]) for f in maps],off)[0]
        if t>-5:null.append(t)
    null=np.array(null);lim=np.quantile(null,.99);r=[]
    for k in KNOWN+FRAG:
        t,o=best(maps,pr(k),off);r.append(dict(test=name,fragment=k,sn=t,along=o[0],across=o[1],p=(1+(null>=t).sum())/(1+len(null)),passed=t>lim))
    r=pd.DataFrame(r);print(name,visits,'99% of random places',round(lim,2),'median',round(np.median(null),2));print(r.round(4).to_string(index=False));r.to_csv(root/f'test6-{name}.csv',index=False);return r
if __name__=="__main__":main(sys.argv[1],sys.argv[2:],check=sys.argv[1]!='rehearsal')
