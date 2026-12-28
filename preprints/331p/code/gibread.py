"""Read the final fits: mass and date of the main group, and the common plane with its pole. Writes gibbs/final.json. usage: gibread.py"""
from gibsolve import *
from scipy.optimize import minimize
def ecl2eq(v):
    e=np.deg2rad(23.4392911);return np.array([v[0],v[1]*np.cos(e)-v[2]*np.sin(e),v[1]*np.sin(e)+v[2]*np.cos(e)])
def ang(v):return np.rad2deg(np.arctan2(v[1],v[0]))%360,np.rad2deg(np.arcsin(v[2]/np.linalg.norm(v)))
if __name__=="__main__":
    r=pd.read_csv(root/'final-mass.csv');rho=np.linspace(1,1600,1600);T=np.arange(r.t.min(),r.t.max(),.05);C=surface(r,rho,T);V=4/3*np.pi*771.**3/1e11;out={}
    def rep(lab,S,clock=('F2','F5','F6')):
        c=sum(C[k] for k in dict.fromkeys(list(clock)+list(S)));m=c.min(1);i=int(np.argmin(m));a=rho[m<m[i]+1];b=rho[m<m[i]+3.84];tt=c.min(0);w=T[tt<tt.min()+3.84];q=dict(density=rho[i],lo68=a.min(),hi68=a.max(),lo95=b.min(),hi95=b.max(),mass=rho[i]*V,mlo=b.min()*V,mhi=b.max()*V,date=iso(T[int(np.argmin(c[i]))]),t=float(T[int(np.argmin(c[i]))]),dlo=iso(w.min()),dhi=iso(w.max()),chi2=float(m[i]),zero=float(m[0]-m[i]),d1600=float(np.interp(1600,rho,m)-m[i]));out[lab]=q;print(f"{lab:26s} density {q['density']:.0f} (68% {q['lo68']:.0f}-{q['hi68']:.0f}, 95% {q['lo95']:.0f}-{q['hi95']:.0f}) mass {q['mass']:.1f} ({q['mlo']:.1f}-{q['mhi']:.1f})e11, {q['date']} ({q['dlo'][5:]} to {q['dhi'][5:]}), chi2 {q['chi2']:.1f}, zero +{q['zero']:.0f}, 1600 +{q['d1600']:.0f}")
    rep('fast three',[]);[rep(k,[k]) for k in ('A','F1','F3','O')];rep('A, F1',['A','F1']);rep('all seven',MAIN);rep('all but O',['A','F1','F3']);F,D=positions();dof=sum(2*len(D[k]) for k in MAIN)-3*len(MAIN)-2;print('data',sum(2*len(D[k]) for k in MAIN),'dof',dof,'p',round(float(X2.sf(out['all seven']['chi2'],dof)),3));out['dof']=dof;out['ndata']=sum(2*len(D[k]) for k in MAIN)
    best=out['all seven'];mu=GK*best['density']*1e9*4/3*np.pi*.771**3;W={}
    for k in MAIN+['H=Q','F4','B']:
        ob={v:x for v,(x,s) in D[k].items()};sg={v:err(s) for v,(x,s) in D[k].items()}
        if k in MAIN:W[k]=fitjob((k,ob,sg,best['t'],mu,[best['t'],day(OWN.get(k,'2011-06-19'))]))
        else:
            g=np.arange(day(OWN[k])-(10 if k=='H=Q' else 20 if k=='F4' else 60),day(OWN[k])+(25 if k=='H=Q' else 40 if k=='F4' else 400),2. if k!='B' else 20.);z=[fitjob((k,ob,sg,t,mu,[t,day(OWN[k])])) for t in g];c=np.array([a['chi2'] for a in z]);W[k]=z[int(np.argmin(c))];ok=g[c<c.min()+3.84];W[k]['lo'],W[k]['hi']=iso(ok.min()),iso(ok.max())
        z=W[k];z['ndata']=2*len(ob);z['v']=np.array([z['x'],z['y'],z['z']]);c=np.zeros((3,3))
        for i in range(3):
            for j in range(i,3):c[i,j]=c[j,i]=z[f'c{i}{j}']
        z['C']=c
    N=basis(F.g.body,np.array([best['t']]))[0][2]
    def plane_fit(S):
        def f(q):
            n=np.array([np.cos(q[0])*np.cos(q[1]),np.sin(q[0])*np.cos(q[1]),np.sin(q[1])]);return sum((n@W[k]['v'])**2/(n@W[k]['C']@n) for k in S)
        s=min((minimize(f,[a,b],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-6)) for a in (0,1.5,3.,4.5) for b in (.9,1.3)),key=lambda s:s.fun);q=s.x;H=np.array([[ (f(q+np.array(a)*1e-4+np.array(b)*1e-4)-f(q+np.array(a)*1e-4-np.array(b)*1e-4)-f(q-np.array(a)*1e-4+np.array(b)*1e-4)+f(q-np.array(a)*1e-4-np.array(b)*1e-4))/4e-8 for b in ((1,0),(0,1))] for a in ((1,0),(0,1))])/2;E=np.linalg.inv(H);n=np.array([np.cos(q[0])*np.cos(q[1]),np.sin(q[0])*np.cos(q[1]),np.sin(q[1])]);n*=np.sign(n@N);return n,s.fun,np.rad2deg(np.sqrt(E[0,0])*np.cos(q[1])),np.rad2deg(np.sqrt(E[1,1]))
    for S in (['F2','F5','F6'],['A','F2','F5','F6'],['A','F2','F5','F6','O'],MAIN):
        n,c,e1,e2=plane_fit(S);lo,la=ang(n);ra,de=ang(ecl2eq(n));tilt=np.rad2deg(np.arccos(n@N));off={k:(round(float(np.rad2deg(np.arcsin(n@z['v']/np.linalg.norm(z['v'])))),2),round(float(np.rad2deg(np.sqrt(n@z['C']@n)/np.linalg.norm(z['v']))),2)) for k,z in W.items()};print('\nplane from',S,'chi2',round(c,1),'for',len(S)-2,'pole ecliptic',round(lo,1),round(la,1),'+-',round(e1,2),round(e2,2),'equatorial',round(ra,1),round(de,1),'tilt to orbit',round(tilt,1));print('   angle out of the plane (deg, error):',off);out['plane '+' '.join(S)]=dict(lon=lo,lat=la,ra=ra,dec=de,tilt=tilt,elon=e1,elat=e2,chi2=c,off=off)
    for k,z in W.items():print(k,'date',iso(z['t']),z.get('lo',''),z.get('hi',''),'chi2',round(z['chi2'],1),'data',z['ndata'],'speed',round(np.linalg.norm(z['v']),2),'radial, transverse, normal',np.round([z['vr'],z['vt'],z['vn']],2));out['body '+k]=dict(date=iso(z['t']),lo=z.get('lo'),hi=z.get('hi'),chi2=z['chi2'],n=z['ndata'],speed=float(np.linalg.norm(z['v'])),vr=z['vr'],vt=z['vt'],vn=z['vn'])
    json.dump(out,open(root/'final.json','w'),indent=1,default=float)
