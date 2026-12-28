"""Refit the old astrometry, forecast and evaluate withheld epochs of 331P."""
from gibgeo import *
from scipy.optimize import minimize_scalar
def errors(d,key,method='common',s=.018):
    # Table 2 gives absolute errors. Test sensitivity to applying them
    # directly, despite the unreported common component of the plate errors.
    n=len(d)
    if method=='absolute':
        return np.hypot(*[np.column_stack([d[k+'era'],d[k+'edec']]) for k in key])
    a=np.full((n,2),s)
    if method=='dates':
        ids=d.utc.str[:10]
        a*=np.sqrt(ids.map(ids.value_counts()).values[:,None])
    return a
def linear(y,A,sigma):
    X=A/sigma.ravel()[:,None]
    b=y.ravel()/sigma.ravel()
    v=np.linalg.lstsq(X,b,rcond=1e-14)[0]
    return v,np.square(b-X@v).sum()
def refit(g,ex,y,sigma,t0,t1,sn=False):
    a=ex['plane'].reshape(-1,6)
    def score(t):
        return linear(y,a@g.initial(t),sigma)[1]
    result=minimize_scalar(score,method='bounded',bounds=(t0,t1),options={'xatol':.0001})
    t=result.x
    v,stat=linear(y,a@g.initial(t),sigma)
    def residual(q):
        return (a@(g.initial(q[0])@q[1:])-y.ravel())/sigma.ravel()
    p=least_squares(residual,[t,*v],x_scale=[50.,1,1,1],bounds=([t0,-np.inf,-np.inf,-np.inf],[t1,np.inf,np.inf,np.inf]),ftol=3e-13,xtol=3e-13)
    c=np.linalg.inv(p.jac.T@p.jac)
    if sn:c*=max(1.,np.sum(p.fun**2)/(len(p.fun)-4))
    return p.x,c,p.fun.reshape(-1,2)*sigma,np.sum(p.fun**2)
def future(g,o,p,c):
    t,*v=p
    a=g.initial(t)
    dr=((g.initial(t+.01)-g.initial(t-.01))@v)/.02
    y=o['plane'].reshape(-1,6)
    d=y@np.column_stack([dr,a])
    return (y@(a@v)).reshape(-1,2),d@c@d.T
def sweep(g,label='CB',weights='common',begin='2009-01-05',end='2015-10-01',extra=None):
    d,m=obs(*label)
    s=errors(d,label,weights)
    times=d.jd.values
    if extra is not None:
        tt,mm,ss=extra
        times=np.r_[times,tt];m=np.vstack([m,mm]);s=np.vstack([s,ss])
    o=g.observer(times)
    a=o['plane'].reshape(-1,6)/s.ravel()[:,None]
    t=np.arange(day(begin),day(end),.5)
    X=a@g.initial(t)
    b=m.ravel()/s.ravel()
    v=np.linalg.solve(X.transpose(0,2,1)@X,(X.transpose(0,2,1)@b)[:,:,None])[:,:,0]
    score=((np.sum(X*v[:,None,:],axis=2)-b)**2).sum(axis=1)
    local=find_peaks(-score)[0]
    records=[]
    for i in local[np.argsort(score[local])]:
        p,c,r,j=refit(g,o,m,s,t[i]-5.,t[i]+5.,sn=weights=='common')
        e=np.sqrt(np.diag(c))
        records.append(dict(pair=label,weights=weights,j=j,rms=np.mean(r*r)**.5,utc0=iso(p[0]),tdb=p[0],vr=p[1],vt=p[2],vn=p[3],dt=e[0],dvr=e[1],dvt=e[2],dvn=e[3]))
    return pd.DataFrame(records),pd.DataFrame({'t':t,'chi2':score,'vr':v[:,0],'vt':v[:,1],'vn':v[:,2]})
epochs=dict(CB1=('2011-06-01','2012-07-01'),CB2=('2013-06-01','2014-06-01'),BP=('2010-10-01','2011-10-01'),AP=('2011-04-01','2011-07-01'),BA=('2011-04-01','2011-07-01'))
def ref(g,label,weights='common',keep=None):
    d,m=obs(*label[:2])
    s=errors(d,label[:2],weights)
    if keep is not None:d=d[keep];m=m[keep];s=s[keep]
    o=g.observer(d.jd)
    return refit(g,o,m,s,*map(day,epochs[label]),sn=(weights=='common'))
def freeze(g):
    d,m=obs('C','B')
    p=later()
    visit=p.groupby('visit').jd.mean()
    new=g.observer(visit);full=g.observer(p.jd)
    covs={};rows=[];loo=[];summ=[];ests=p[['obs_id','visit','group','jd']].copy()
    nights=d.utc.str[:10]
    for label in epochs:
        for weights in ('common','absolute','dates'):
            b,c,r,j=ref(g,label,weights)
            yh,C0=future(g,new,b,c)
            sig=np.sqrt(np.diag(C0)).reshape(-1,2)
            tag=label+'_'+weights
            covs[tag]=C0
            rows.append(dict(label=label,weights=weights,j=j,rms=np.mean(r*r)**.5,epoch=iso(b[0]),tdb=b[0],dt=np.sqrt(c[0,0]),vr=b[1],vt=b[2],vn=b[3]))
            if weights=='common':
                a=g.offset(full,b[0],b[1:])
                for j,k in enumerate(['e','n']):ests[label+k]=a[:,j]
            for i,k in enumerate(visit.index):
                summ.append(dict(label=label,weights=weights,visit=k,jd=visit[k],e=yh[i,0],n=yh[i,1],de=sig[i,0],dn=sig[i,1],sep=np.linalg.norm(yh[i])))
        if label.startswith("CB"):
            for night in nights.unique():
                b,c,r,j=ref(g,label,'common',nights!=night)
                yh,C0=future(g,new,b,c)
                loo.append(dict(label=label,without=night,epoch=iso(b[0]),tdb=b[0],e1=yh[0,0],n1=yh[0,1],e2=yh[1,0],n2=yh[1,1]))
    a=pd.DataFrame(rows);b=pd.DataFrame(summ);f=pd.DataFrame(loo)
    print(a[['label','weights','epoch','dt','j','rms','vr','vt','vn']].round(5).to_string(index=False))
    print(b[b.label.isin(['CB1','CB2','BP'])].drop(columns='jd').round(4).to_string(index=False))
    print(f.groupby('label')[['e1','n1','e2','n2']].agg(['min','max']).round(4))
    a.to_csv(root/'old.csv',index=False);b.to_csv(root/'predicted.csv',index=False);f.to_csv(root/'leave-dates.csv',index=False)
    ests.to_csv(root/'track.csv',index=False);np.savez(root/'prediction-cov.npz',**covs)
if __name__=="__main__":
    g=Geometry()
    freeze(g)
    ds=[]
    for k in ('CB','BP','BA','AP','CP','CA'):
        for method in ('common','absolute','dates'):
            a,b=sweep(g,k,method)
            if method=='common':
                print(k,a.iloc[:5][['utc0','j','rms','vr','vt','vn']].round(5).to_string(index=False))
                b.to_csv(root/(k+'-release.csv'),index=False)
            ds.append(a)
    pd.concat(ds).to_csv(root/'old-minima.csv',index=False)
