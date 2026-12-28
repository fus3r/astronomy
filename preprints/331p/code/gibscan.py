"""With all known bodies hidden, do the remaining faint sources pick the same launch date and plane? usage: gibscan.py"""
from gibdeep import *
def init():
    global _F,_M
    _F,O=load_obs();_M=mask(maps(),_F,O)
def one(a):
    kind,t,x,y=a;K=Stack(_F,np.array([x,y,-1.]),t,vr=(-24,14,.12),vt=(-9,13,.008));h=K.run(_M,lim=5.);z=np.array([q['Z'] for q in h]);return dict(kind=kind,date=iso(t),t=t,x=x,y=y,n5=len(z),n6=int((z>6).sum()),n7=int((z>7).sum()),power=float(np.clip(z-5,0,None).sum()),top=float(z.max()) if len(z) else 0.)
if __name__=="__main__":
    T0=day('2011-06-19');X,Y=.2926,.0339;J=[('date',day(d),X,Y) for d in pd.date_range('2010-12-01','2012-01-31',freq='15D').strftime('%Y-%m-%d')]+[('tilt',T0,x,Y) for x in np.arange(-.6,.91,.1)]+[('tilt2',T0,X,y) for y in np.arange(-.5,.51,.1)]
    with ProcessPoolExecutor(5,initializer=init) as ex:r=pd.DataFrame(ex.map(one,J,chunksize=2))
    r.to_csv(root/'scan.csv',index=False)
    for k,g in r.groupby('kind'):print('\n',k);print(g[['date','x','y','n5','n6','n7','power','top']].round(2).to_string(index=False))
