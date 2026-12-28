"""Two-sided reading of the orbit-synchronous width test: twin, cleared or undecided.

The published photocentre orbit and the dwarf mass-luminosity relation leave two solutions for each
candidate: a dark companion (gain near 0) or a near-equal pair (gain near 1). 'twin' is the strong
rule fixed before the Keck comparison. 'cleared' needs an upper limit far below a twin, a test that
the published orbit errors would not have hidden one, and small image broadening on any orbit.
"""
from gefit import *
SENS_AMP=.85        # a twin's scale is overestimated when its mass was read from the light of two stars
def campbell_units(w,node,i):
    cw,sw=np.cos(w),np.sin(w);cb,sb=np.cos(node),np.sin(node);c=np.cos(i)
    return cw*cb-sw*sb*c,cw*sb+sw*cb*c,-sw*cb-cw*sb*c,-sw*sb+cw*cb*c      # A,B,F,G over a
def path(t,theta,P,e,tp,A,B,F,G):
    """Projected separation in units of the relative semi-major axis. Elements are columns (draws,1)."""
    M=2.*np.pi*(((t*T-tp)/P)%1.)
    E=M+np.sign(np.sin(M))*.85*e
    for _ in range(14):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    x=np.cos(E)-e;y=np.sin(E)*np.sqrt(1.-e*e)
    return (B*x+G*y)*np.sin(theta)+(A*x+F*y)*np.cos(theta)
def corr_periastron(o):
    """Correlation of the argument and time of periastron, near one for almost circular orbits."""
    k={'Orbital':61,'OrbitalPoorlyConstrained':61,'OrbitalAlternative':89}.get(o.solution_type)
    s=getattr(o,'correlations',None)
    if k is None or not isinstance(s,str):return 0.
    r=s.strip('()[]').split(',')
    try:c=float(r[k])
    except (ValueError,IndexError):return 0.
    return float(np.clip(c,-.9999,.9999)) if np.isfinite(c) else 0.
def draws(o,n=200,seed=11):
    """Orbits within the published errors, or None when the errors do not describe the orbit."""
    er=[o.period_error,o.eccentricity_error,o.t_periastron_error,o.arg_periastron_error,o.inclination_error,o.pos_ascending_node_error]
    if not np.isfinite(er).all() or o.period_error>.5*o.period or o.eccentricity_error>.5 or o.t_periastron_error>2.*o.period:return None
    rng=np.random.default_rng([seed,int(o.source_id)%(2**31)])
    z=rng.standard_normal((6,n));c=corr_periastron(o)
    P=o.period+o.period_error*z[0];P=np.maximum(P,.3*o.period)
    e=np.clip(abs(o.eccentricity+o.eccentricity_error*z[1]),0,.97)
    tp=o.t_periastron+o.t_periastron_error*z[2]
    w=np.deg2rad(o.arg_periastron+o.arg_periastron_error*(c*z[2]+np.sqrt(1.-c*c)*z[3]))
    i=np.deg2rad(o.inclination+o.inclination_error*z[4]);node=np.deg2rad(o.pos_ascending_node+o.pos_ascending_node_error*z[5])
    A,B,F,G=campbell_units(w,node,i)
    return [k[:,None] for k in (P,e,tp,A,B,F,G)]
def sensitivity(v,o,coef,band):
    """Gain the frozen estimator returns for a real twin whose true orbit is a draw from the errors."""
    d=draws(o)
    if d is None:return dict(rec05=np.nan,rec50=np.nan)
    u=path(v.year.to_numpy()[None,:]-2017.5,np.deg2rad(v.theta.to_numpy())[None,:],*d)
    f=response(o.two*u,v.pitch.to_numpy()[None,:],band,amp=SENS_AMP)
    g=f@coef
    return dict(rec05=np.quantile(g,.05),rec50=np.median(g))
def anyorbit(v,o,band,nboot=400):
    """Broadening shared by all detectors of a transit, over that expected from a twin at any phase."""
    y=measure(v,band);x=response(o.two*v.u.to_numpy(),v.pitch.to_numpy(),band,amp=SENS_AMP);B=design(v)
    w=np.ones(len(y))
    for k in range(6):
        M=np.linalg.pinv(B.T@(w[:,None]*B),hermitian=True)
        r=y-B@(M@(B.T@(w*y)))
        scale=max(10.,1.4826*np.median(abs(r-np.median(r))))
        if k<5:w=1./np.sqrt(1.+(r/(1.8*scale))**2)
    s=x-B@(M@(B.T@(w*x)))
    r=np.clip(r,-6.*scale,6.*scale)
    ids,inv=np.unique(v.tid.to_numpy(),return_inverse=True);n=np.bincount(inv)
    m=np.bincount(inv,r)/n;X=(np.bincount(inv,s)/n)**2
    within=np.bincount(inv,(r-m[inv])**2)/np.maximum(n-1,1)
    noise=np.sum(within*(n-1))/np.sum(n-1)
    V=m**2-noise/n
    rng=np.random.default_rng(5);k=rng.integers(0,len(ids),(nboot,len(ids)))
    boot=V[k].mean(axis=1)/X[k].mean(axis=1)
    a=V.mean()/X.mean();f=lambda q:np.sign(q)*np.sqrt(abs(q))
    return dict(any=f(a),any_hi=f(np.quantile(boot,.975)),any_lo=f(np.quantile(boot,.025)),twin_rms=np.sqrt(X.mean()),transit_rms=np.sqrt(np.mean(m**2)))
def verdict(q):
    """Fixed labels, in this order.
    twin       strong orbit-locked broadening of a size the published orbit allows
    other      strong, but too large for the published orbit
    cleared+   both routes below
    cleared    gain limit far below a twin, and either the orbit errors could not hide one (rec05)
               or the broadening on any orbit is under half of a twin's (any_hi)
    suspect    broadening as large as a twin's, but not locked to the published orbit
    undecided  everything else that is covered
    """
    if not q['covered']:return 'uncovered'
    if q['strong']:return 'other' if q['gain']-3.*q['se']>1.5 else 'twin'
    low=q['gain']+3.*q['se']<.4;locked=q['rec05']>=.5;free=q['any_hi']<.5
    if low and locked and free:return 'cleared+'
    if low and (locked or free):return 'cleared'
    if q['any_lo']>.6 and q['twin_rms']>=80.:return 'suspect'
    return 'undecided'
def decide(v,o):
    """v holds selected windows, with u computed for orbit o."""
    band=choose(o)
    q,coef,r=analyze(v,o)
    q.update(sensitivity(v,o,coef,band));q.update(anyorbit(v,o,band))
    q['covered']=bool(q['days']>=12 and q['eff']>=4.)
    q['strong']=bool(q['covered'] and q['gain']>.4 and q['z']>=3 and q['lmin']>0.)
    q['wide']=bool(q['covered'] and q['twin_rms']>=100.)      # set by scale and coverage, not by the outcome
    q['verdict']=verdict(q)
    return q,coef
