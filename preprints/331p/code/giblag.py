"""For each body: the launch date that appears without gravity, measured and as expected for two masses, using the body's own velocity.
Also forecasts for 2027. Adds to gibbs/extra.json. usage: giblag.py"""
from gibextra import *
def lag(job):
    k,v,mu,t0,vis=job;c=gibpull.setup();F=c['F'];S=gibpull.fly(t0,np.array(v),mu);y=np.concatenate([F.geo['plane'][F.V.index(w)].reshape(2,6)@S for w in vis]);b=[]
    for t in np.arange(t0-90,t0+25,.5):
        A=np.einsum('kij,jl->kil',F.geo['plane'],F.g.initial(t))[[F.V.index(w) for w in vis]].reshape(-1,3);z,*_=np.linalg.lstsq(A,y,rcond=None);b.append(((y-A@z)**2).sum())
    return float(np.arange(t0-90,t0+25,.5)[int(np.argmin(b))]-t0)
if __name__=="__main__":
    F,D=positions();fin=json.load(open(root/'final.json'));best=fin['all seven'];t0=best['t'];MU=GK*best['density']*1e9*V;MP=GK*1600*1e9*V;J=[];lab=[]
    for m,name in ((MU,'fit'),(MP,'published')):
        for k in MAIN:
            ob={v:x for v,(x,s) in D[k].items()};sg={v:err(s) for v,(x,s) in D[k].items()};z=fitjob((k,ob,sg,t0,m,[t0,day(OWN.get(k,'2011-06-19'))]));J.append((k,[z['vr'],z['vt'],z['vn']],m,t0,list(D[k])));lab.append((name,k,float(np.linalg.norm([z['vr'],z['vt'],z['vn']]))))
    with ProcessPoolExecutor(7) as ex:L=list(ex.map(lag,J))
    ex_=json.load(open(root/'extra.json'));ex_['lag']=[dict(mass=n,k=k,speed=s,days=l) for (n,k,s),l in zip(lab,L)];print(pd.DataFrame(ex_['lag']).pivot(index='k',columns='mass',values=['days','speed']).round(1).to_string())
    # where the bodies will be: geocentric offsets from the primary, arcsec
    g=F.g;R=[];jd=np.array([day(d) for d in pd.date_range('2027-01-01','2027-06-28',freq='15D').strftime('%Y-%m-%d')]);E=[]
    try:
        r=g.body(jd)-g.earth(jd);dist=np.linalg.norm(r,axis=1);sun=g.body(jd);el=np.rad2deg(np.arccos(np.clip(-(r*g.earth(jd)).sum(1)/dist/np.linalg.norm(g.earth(jd),axis=1),-1,1)));print(pd.DataFrame(dict(date=[iso(x) for x in jd],distance=dist.round(2),sun=np.linalg.norm(sun,axis=1).round(2),elongation=el.round(0))).to_string(index=False))
        ex_['window']=dict(date=[iso(x) for x in jd],distance=dist.tolist(),elongation=el.tolist())
    except Exception as e:print('window failed',type(e).__name__,e)
    json.dump(ex_,open(root/'extra.json','w'),default=float)
