"""Locked TESS test. Train extraction on 43, evaluate on remaining sectors."""
from tessflux import *
from tessdiff import save
PSF=np.array([0.,0.,.70,.70,0.,.13])
def predictions(t):
 obs=vector(21 if t[0]<2460000 else 25)(t)
 d=record(Time(t,scale='tdb',format='jd').utc.jd,0,0,'r',obs)
 assert np.isfinite(d.t).all()
 a=pd.read_csv("ellpre.csv")
 p,q=unpack(a.iloc[0]),unpack(a[a.B>0].iloc[0])
 # Include a 0.125-revolution (45 degree) wrong-phase test for each sense. Lightcurve is double-peaked.
 out=[]
 for u in [p,q,p.copy(),q.copy()]:
  if len(out)==2 or len(out)==3:u[1]+=.125
  out.append(10**(-.4*ell(*inputs(d)[:3],u))-1)
 return np.column_stack(out),d
def extract_product(path):
 d=dict(np.load(path))
 t=d['t'];m,v=predictions(t)
 sep=np.hypot((v.ra-d['ra'])*np.cos(np.radians(d['dec'])),v.dec-d['dec'])*3600
 print(path.name,'sky errors arcsec',np.percentile(sep,[1,50,99]).round(2))
 out=pd.DataFrame(dict(jd=t,tdb_emit=v.t,ra=d['ra'],dec=d['dec'],x=d['p'][:,0],y=d['p'][:,1],quality_noise=d['s'],retro=m[:,0],pro=m[:,1],rshift=m[:,2],pshift=m[:,3],sep=sep))
 for o,xy in zip(['C','E','W'],[(0.,0.),(4.,0.),(-4.,0.)]):
  f,err,ok=extract(d,PSF,*xy)
  out['flux'+o],out['sig'+o],out['ok'+o]=f,err,ok
 return out
def days(d,tag,loc):
 f=d['flux'+loc].to_numpy();t=d.jd.to_numpy()
 m=d[['retro','pro','rshift','pshift']].to_numpy()
 e=d['sig'+loc].to_numpy();q=d['ok'+loc].to_numpy(bool)
 a,imp,s,y,x,w,xy,xx=gains(t[q],f[q],1/e[q]**2,m[q])
 g=pd.DataFrame(np.column_stack([xy,xx,w*y*y]),columns=[a+str(j) for a in ['xy','xx'] for j in range(4)]+['yy'])
 g['day']=np.floor(t[q]-2457000).astype(int)
 g['tag']=tag
 g['n']=1
 print(tag,loc,'N',len(g),'med scatter',np.round([np.median(f[q]),s],2),'amp',a.round(2),'improve',imp.sum(0).round(1))
 return g.groupby(['tag','day'],as_index=False).sum()
def summary(g,n=4000):
 # Sample whole observing days, shared across detectors in a given sector.
 rng=np.random.default_rng(699343)
 _,index=np.unique(g.day,return_inverse=True)
 h=index.max()+1
 mul=np.vstack([np.ones(h),rng.multinomial(h,np.full(h,1/h),size=n)])[:,index]
 tot=np.zeros((n+1,4))
 syy=mul@g.yy.to_numpy()
 for tag in g.tag.unique():
  v=g.tag==tag
  a=mul[:,v]@g.loc[v,['xy'+str(i) for i in range(4)]].to_numpy()
  b=mul[:,v]@g.loc[v,['xx'+str(i) for i in range(4)]].to_numpy()
  tot+=np.maximum(0.,a)**2/np.maximum(b,1.e-9)
 rem=tot/np.maximum(syy[:,None],1.e-9)
 gain=rem[:,0]-rem[:,1]
 return dict(n=int(g.n.sum()),days=h,retro=rem[0,0],pro=rem[0,1],shiftR=rem[0,2],shiftP=rem[0,3],gain=gain[0],lo=np.quantile(gain[1:],.025),hi=np.quantile(gain[1:],.975))
def run(sectors):
 tables={'C':[],'E':[],'W':[]}
 records=[]
 for sector in sectors:
  files=sorted(Path().glob(f'diff{sector}_*.npz'))
  if not files:
   save(int(sector))
   files=sorted(Path().glob(f'diff{sector}_*.npz'))
  for path in files:
   tag=path.stem[4:]
   d=extract_product(path)
   d.to_csv('lc'+tag+'.csv.gz',index=False)
   for loc in tables:
    z=days(d,tag,loc);z['sector']=str(sector)
    tables[loc].append(z)
 for loc,l in tables.items():
  g=pd.concat(l,ignore_index=True)
  g.to_csv('daily'+loc+'.csv',index=False)
  for s in list(g.sector.unique())+['reserved']:
   v=g[g.sector==s] if s!='reserved' else g[g.sector!='43']
   if not len(v):continue
   records.append(dict(sector=s,position=loc,**summary(v)))
 out=pd.DataFrame(records)
 out.to_csv('tessblind.csv',index=False)
 print(out.round(5).to_string(index=False))
if __name__=='__main__':run(sys.argv[1:] or ['43','44','45','92'])
