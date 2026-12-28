"""Estimate excess variance locked to a given published orbit.
All targets are treated independently. No Keck velocities or spectral classes here.
"""
from geprofile import *
def rotate(u,theta,angle):
    return u*np.cos(angle)+theta*np.sin(angle)
def choose(o):
    d=o.two*(1.+o.eccentricity)
    if d<=52.:return '26'
    if d<=72.:return '25'
    if d<=98.:return '14'
    if d<=147.:return '13'
    return '12'
def power(band,pitch):
    j,k=map(int,band)
    return (18.*pitch/(2.*np.pi))**2/(k*k-j*j)
def measure(d,band):
    c=power(band,d.pitch.to_numpy())
    return -np.expm1(-d['w'+band].to_numpy()/c)*c
def response(x,pitch,band,amp=1.,frac=.5):
    j,k=map(int,band);c=power(band,pitch)
    v=(np.pi/(18.*pitch))*np.sqrt(max(0.,amp))*x
    q=4.*frac*(1.-frac)
    return c*q*(np.sin(k*v)**2-np.sin(j*v)**2)/(1.-q*np.sin(j*v)**2)
def selection(a):
    keep=(abs(a.mismatch)<.025)&np.isfinite(a.w26)&np.isfinite(a.w12)&a.flux.between(3.e4,3.e6)
    d=a[keep].copy()
    d=d[d.groupby('tid').row.transform('size')>=4]
    return d.sort_values('year').reset_index(drop=True)
def design(d,mode='normal'):
    t=d.year.to_numpy()-2017.5
    k=d.fov.to_numpy()-.5*3
    a=d.ac.to_numpy()/1000.-1.
    p=(d.center.to_numpy()%1.)*np.pi*2.
    theta=np.deg2rad(2.*d.theta.to_numpy())
    e=(d.center.to_numpy()-8.5)
    columns=[np.ones(len(t)),k,t,k*t,t*t]
    if mode!='simple':
        columns.extend([a,a*a,a*k,np.cos(p),np.sin(p),e,e*e,d.acmid.to_numpy(),d.acmid.to_numpy()**2])
        for col in ['gate','row','strip','n']:
            var=d[col]
            for z in sorted(set(var))[1:]:columns.append((var.to_numpy()==z)*1.)
    if mode!='angle':columns.extend([np.sin(theta),np.cos(theta)])
    if mode=='extended':
        columns.extend([np.sin(2.*theta),np.cos(2.*theta),np.cos(2.*p),np.sin(2.*p)])
        for k1 in range(1,8):columns.append(k*(d.row.to_numpy()==k1))
        for t0 in [2016.,2017.3,2018.6]:columns.append(np.where(t>t0-2017.5,k,0.))
    z=np.column_stack(columns)
    u,s,v=np.linalg.svd(z,full_matrices=False)
    return u[:,s>s[0]*1.e-7]
def resfit(x,y,B,groups,it=6):
    # Regress y on the signal plus an orthogonal basis of nuisance variables.
    norm=np.linalg.norm(x)
    Z=np.column_stack([x/norm,B]);n=len(y)
    w=np.ones(n)
    for k in range(it):
        M=np.linalg.pinv(Z.T@(w[:,None]*Z),hermitian=True)
        theta=M@(Z.T@(y*w))
        r=y-Z@theta
        if k+1<it:
            scale=max(10.,1.4826*np.median(abs(r-np.median(r))))
            w=1./np.sqrt(1.+(r/(1.8*scale))**2)
    # Exact deletion of each cluster from the last weighted linear problem.
    ids,inv=np.unique(groups,return_inverse=True)
    coef=(Z@M[:,0])*w/norm
    infl=np.bincount(inv,weights=coef*r)
    info=np.bincount(inv,weights=coef**2/w)
    info/=info.sum()
    jack=[]
    for j in range(len(ids)):
        use=inv==j;z=Z[use];wa=w[use]
        # A dropped group can remove the only observation at a given gate.
        # Solve the remaining normal equations, with empty nuisance directions removed.
        A=Z.T@(w[:,None]*Z)-z.T@(wa[:,None]*z)
        b=Z.T@(w*y)-z.T@(wa*y[use])
        jack.append(np.linalg.lstsq(A,b,rcond=1.e-10)[0][0]/norm)
    jack=np.asarray(jack)
    se=np.std(jack)*np.sqrt(len(ids)-1)
    return dict(gain=theta[0]/norm,se=se,se0=np.linalg.norm(infl),z=theta[0]/(norm*se),
                lmin=jack.min(),lmax=jack.max(),days=len(ids),eff=1./(info@info),top=max(info),rms=scale,
                n=n),coef,r
def analyze(v,o,mode='normal',band=None):
    if band is None:band=choose(o)
    x=o.two*v.u.to_numpy()
    pitch=v.pitch.to_numpy()
    sig=response(x,pitch,band)
    y=measure(v,band)
    B=design(v,mode)
    day=np.cumsum(np.r_[False,np.diff(v.year.to_numpy())>1./365.25])
    q,coef,r=resfit(sig,y,B,day)
    q.update(key=o.key,band=band,mode=mode,nscan=v.tid.nunique(),cols=B.shape[1],two=o.two)
    # Interpolate nonlinear template response using the final weights.
    s=np.linspace(0.,2.25,226)
    f=np.array([coef@response(x,pitch,band,b) for b in s])
    k=np.argmax(f)
    q['amax']=s[k]
    q['predicted']=q['gain']<=f[k] and q['gain']>=0.
    for sign,tag in [(0,'rel'),(1,'plus'),(-1,'minus')]:
        q[tag]=o.two*np.sqrt(np.interp(q['gain']+sign*q['se'],f[:k+1],s[:k+1]))
    q['score']=.8*(q['gain']-.40)/(q['se']**2+.20**2)
    q['baseline']=np.std(B@(B.T@sig))
    q['scale']=np.std(sig-B@(B.T@sig))
    return q,coef,r
def report(v,o):
    variants=[('normal',None),('simple',None),('extended',None),('angle',None)]
    variants+=[('normal',k) for k in ['12','13','14','25','26'] if k!=choose(o)]
    q=[]
    for mode,b in variants:
        z,coef,r=analyze(v,o,mode,b)
        q.append(z|dict(part='full'))
    for tag,sel in [('one',v.fov==1),('two',v.fov==2),('early',v.year<2017.5),('late',v.year>=2017.5)]:
        sub=v[sel]
        if sub.tid.nunique()<10:continue
        z,coef,r=analyze(sub,o)
        q.append(z|dict(part=tag))
    return pd.DataFrame(q)
def sample_results(name):
    h=hosts()
    raw=pd.read_csv(D/(name+'-measure.csv.gz'))
    trials=[]
    for sid,a in raw.groupby("source_id"):
        o=h.loc[sid]
        v=selection(a)
        if v.tid.nunique()<10:
            print(o.key,'too few transits',v.tid.nunique());continue
        t=report(v,o)
        if name=='pilot':
            print(t[['key','band','mode','part','nscan','gain','se','z','two','rel','eff','lmin','lmax']].round(3).to_string(index=False),flush=True)
        trials.append(t.assign(source_id=sid))
    d=pd.concat(trials,ignore_index=True)
    d.to_csv(D/(name+'-fits.csv'),index=False)
    return d
if __name__=="__main__":
    for key in sys.argv[1:]:sample_results(key)
