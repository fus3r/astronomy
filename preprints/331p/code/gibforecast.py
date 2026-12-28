"""Places of the fragments relative to the primary on 22 January and 15 February 2027, with errors. Writes gibbs/forecast.csv. usage: gibforecast.py"""
from gibextra import *
DATES=['2027-01-22','2027-02-15']
def solve(job):
    k,ob,sg,t,mu,H=job;z=fitjob((k,ob,sg,t,mu,[t,day(OWN.get(k,'2011-06-19'))]));v=np.array([z['vr'],z['vt'],z['vn']]);f=lambda v:H@gibpull.fly(t,v,mu);p=f(v);J=np.column_stack([(f(v+d)-p)/.02 for d in np.eye(3)*.02]);return k,t,mu,z['chi2'],p,J,z
if __name__=="__main__":
    F,D=positions();fin=json.load(open(root/'final.json'));best=fin['all seven'];t0=best['t'];jd=np.array([day(d) for d in DATES]);geo=F.g.observer(jd);H=geo['plane'].reshape(-1,geo['plane'].shape[-1]);S1=(best['hi68']-best['lo68'])/2*INF;J=[]
    for dt,dr in ((0,0),(1,0),(-1,0),(0,1),(0,-1)):
        for k in MAIN:
            ob={v:x for v,(x,s) in D[k].items()};sg={v:err(s) for v,(x,s) in D[k].items()};J.append((k,ob,sg,t0+dt*.5,GK*(best['density']+dr*S1)*1e9*V,H))
    ob={v:x for v,(x,s) in D['F4'].items()};sg={v:err(s) for v,(x,s) in D['F4'].items()};tb=day(fin['body F4']['date'])
    for dt in (0,1,-1):J.append(('F4',ob,sg,tb+dt,GK*best['density']*1e9*V,H))
    N=pd.read_csv(root/'final-search.csv')
    with ProcessPoolExecutor(7) as ex:R=list(ex.map(solve,J))
    rows=[]
    for k in MAIN+['F4']:
        q=[r for r in R if r[0]==k];p=q[0][4];z=q[0][6];B=basis(F.g.body,np.array([q[0][1]]))[0];Cx=np.zeros((3,3))
        for i in range(3):
            for j in range(i,3):Cx[i,j]=Cx[j,i]=z[f'c{i}{j}']
        C=q[0][5]@(B@Cx@B.T*INF**2)@q[0][5].T;var=np.diag(C)+sum(((a[4]-p)**2) for a in q[1:])/2
        for i,d in enumerate(DATES):rows.append(dict(body=k,date=d,east=p[2*i],north=p[2*i+1],err_east=var[2*i]**.5,err_north=var[2*i+1]**.5))
    mu=GK*best['density']*1e9*V
    for i,r in N[(N.Z>6)].reset_index(drop=True).iterrows():
        if abs(r.f15+.19)<.02 and abs(r.p15-.12)<.05:continue
        p=H@gibpull.fly(t0,r[['vr','vt','vn']].to_numpy(float),mu)
        for j,d in enumerate(DATES):rows.append(dict(body='new %.2f'%r.f15,date=d,east=p[2*j],north=p[2*j+1],err_east=np.nan,err_north=np.nan))
    r=pd.DataFrame(rows);r['distance']=np.hypot(r.east,r.north);r['angle']=np.rad2deg(np.arctan2(r.east,r.north))%360;r.to_csv(root/'forecast.csv',index=False);print(r[r.date==DATES[0]].round(2).to_string(index=False))
