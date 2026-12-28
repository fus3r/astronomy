"""Spectral twin test. Line width per transit against the pair predicted by the published photocentre orbit.

RVS has no slit, so a pair separated by w mas along the scan is also shifted by KAPPA*w km/s.
The sign of that shift against the Doppler term is not known from astrometry (the node is ambiguous),
so both signs are fitted and the better one kept, for every star alike.
"""
from rvsread import *
from gefit import relative,D,T as YEAR
import sys
KAPPA=8.7146/58.933          # km/s per mas: one 0.025 nm sample at 860 nm over one along-scan pixel
KS=np.exp(-.5*(np.arange(-4,5)/1.)**2);KS/=KS.sum()
def smooth(a):return np.apply_along_axis(lambda x:np.convolve(x,KS,'same'),-1,a)
def doppler(o,t):
    """Line-of-sight velocity difference of an equal pair at the nominal scale, km/s, up to a sign."""
    M=2*np.pi*(((np.asarray(t)*YEAR-o.t_periastron)/o.period)%1.);e=o.eccentricity
    E=M+np.sign(np.sin(M))*.85*e
    for _ in range(14):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2));w=np.deg2rad(o.arg_periastron)
    a=o.two/o.parallax
    return 4.740470*2*np.pi*a/(o.period/YEAR)*np.sin(np.deg2rad(o.inclination))/np.sqrt(1-e*e)*(np.cos(nu+w)+e*np.cos(w))
class Star:
    def __init__(self,tid,wave,f,e):
        use=(wave>847.4)&(wave<868.6);self.x=np.log(wave[use])*C;self.px=np.median(np.diff(self.x))
        f=f[:,use];e=e[:,use];ok=np.isfinite(f)&np.isfinite(e)&(e>0)
        keep=ok.mean(axis=1)>.9;f,e,ok,tid=f[keep],e[keep],ok[keep],tid[keep]
        snr=np.nanmedian(np.where(ok,f/e,np.nan),axis=1);keep=snr>2.;f,e,ok,tid=f[keep],e[keep],ok[keep],tid[keep]
        self.tid=tid;self.t=times(tid);self.fov=(tid>>15)&3;self.row=(tid>>12)&7
        W=np.where(ok,1./np.where(ok,e,1.)**2,0.);F=np.where(ok,f,0.)
        T=(W*F).sum(0)/np.maximum(W.sum(0),1e-12)
        for _ in range(2):                                    # clip cosmics against the mean
            r=(F-T)*np.sqrt(W);bad=abs(r)>5.;W=np.where(bad,0.,W);T=(W*F).sum(0)/np.maximum(W.sum(0),1e-12)
        F=np.where(W>0,F,T);self.F,self.W,self.T=F,W,T;self.sig=np.sqrt(1./np.median(np.where(W>0,W,np.nan),axis=1))if False else np.nanmedian(np.where(W>0,1./np.sqrt(np.where(W>0,W,1.)),np.nan),axis=1)
        s=smooth(T);d1=np.gradient(s,self.px);d2=np.gradient(d1,self.px)
        z=np.linspace(-1,1,len(s));self.B=np.column_stack([s,s*z,s*z*z,np.ones_like(s),d1,d2]);self.inner=slice(8,-8)
        self.P=np.linalg.pinv(self.B[self.inner]);self.nuis=np.linalg.pinv
        self.y=self.width(F);
        # formal error of the width of one transit, by propagating white noise through the same operator
        K=np.zeros((len(s),len(s)));
        for k,c in zip(range(-4,5),KS):K+=np.diag(np.full(len(s)-abs(k),c),k)
        op=2*(self.P[5]@K[self.inner]);self.ey=self.sig*np.linalg.norm(op)
    def width(self,F):return 2*(smooth(F)[:,self.inner]@self.P[5])        # km^2/s^2 relative to the mean spectrum
    def split(self,d):
        """Response of the estimator to an equal pair with separations d (km/s)."""
        i=np.arange(len(self.T));T=self.T;h=d[:,None]/2/self.px
        S=.5*(np.stack([np.interp(i-k,i,T) for k in h[:,0]])+np.stack([np.interp(i+k,i,T) for k in h[:,0]]))
        # the measured mean already contains the pair, so refer the response to the weighted mean spectrum
        return self.width(S)
def slope(y,X,Z,w,n=5):
    """Weighted robust slope on each column of X with nuisance Z, and its jackknife error over blocks of 3 days."""
    A=np.column_stack([X,Z]);r=np.ones(len(y));k=X.shape[1]
    for _ in range(n):
        q=np.sqrt(w*r);c,*_=np.linalg.lstsq(A*q[:,None],y*q,rcond=1e-9);u=(y-A@c)*np.sqrt(w);s=max(1.,1.4826*np.median(abs(u-np.median(u))));r=1/np.sqrt(1+(u/(2*s))**2)
    return c[:k],r,A
def gains(star,o,theta):
    """Gains for the Doppler term with the sky term of either sign, and for each term alone."""
    t=star.t;v=doppler(o,t);sky=KAPPA*o.two*relative(o,t,np.deg2rad(theta))
    cols=[np.ones(len(t)),(star.fov==star.fov.max())*1.,t]
    for r in np.unique(star.row)[1:]:cols.append((star.row==r)*1.)
    Z=np.column_stack(cols);w=1./(star.ey**2+2.**2)             # 2 km^2/s^2 floor for the instrument
    grp=np.cumsum(np.r_[0,np.diff(t)>1/365.25]);out=dict(n=len(t),days=len(np.unique(grp)),snr=float(np.median(1/star.sig)),ey=float(np.median(star.ey)))
    def run(X):
        g,r,A=slope(star.y,X,Z,w);J=[]
        for b in np.unique(grp):
            m=grp!=b;q=np.sqrt(w*r)[m];J.append(np.linalg.lstsq(A[m]*q[:,None],star.y[m]*q,rcond=1e-9)[0][:X.shape[1]])
        J=np.array(J);se=np.sqrt((len(J)-1)*np.mean((J-J.mean(0))**2,axis=0));q=np.sqrt(w*r);rr=star.y-A@np.linalg.lstsq(A*q[:,None],star.y*q,rcond=1e-9)[0];return g,se,float(np.sum(w*r*rr**2))
    for name,d in [('plus',v+sky),('minus',v-sky),('doppler',v),('sky',sky)]:
        g,se,c=run(star.split(d)[:,None]);out.update({name:g[0],'e_'+name:se[0],'c_'+name:c})
    a='plus' if out['c_plus']<=out['c_minus'] else 'minus'
    out.update(best=out[a],e_best=out['e_'+a],sign=a,vmax=float(np.max(abs(v))),vrms=float(np.sqrt(np.mean(v**2))),skyrms=float(np.sqrt(np.mean(sky**2))),xsd=float(np.std(star.split(v))))
    return out
def nuisance(star):
    cols=[np.ones(len(star.t)),(star.fov==star.fov.max())*1.,star.t]
    for r in np.unique(star.row)[1:]:cols.append((star.row==r)*1.)
    return np.column_stack(cols),1./(star.ey**2+2.**2)
def elements(o,n,seed=11):
    """Orbits within the published errors, as gedecide.draws, keeping the angles that velocity needs."""
    from gedecide import corr_periastron,campbell_units
    er=[o.period_error,o.eccentricity_error,o.t_periastron_error,o.arg_periastron_error,o.inclination_error,o.pos_ascending_node_error]
    if not np.isfinite(er).all() or o.period_error>.5*o.period or o.eccentricity_error>.5 or o.t_periastron_error>2.*o.period:return None
    rng=np.random.default_rng([seed,int(o.source_id)%(2**31)]);z=rng.standard_normal((6,n));c=corr_periastron(o);out=[]
    from types import SimpleNamespace
    for k in range(n):
        w=o.arg_periastron+o.arg_periastron_error*(c*z[2,k]+np.sqrt(1.-c*c)*z[3,k]);i=o.inclination+o.inclination_error*z[4,k];node=o.pos_ascending_node+o.pos_ascending_node_error*z[5,k]
        A,B,F,G=campbell_units(np.deg2rad(w),np.deg2rad(node),np.deg2rad(i))
        out.append(SimpleNamespace(period=max(o.period+o.period_error*z[0,k],.3*o.period),eccentricity=float(np.clip(abs(o.eccentricity+o.eccentricity_error*z[1,k]),0,.97)),
            t_periastron=o.t_periastron+o.t_periastron_error*z[2,k],arg_periastron=w,inclination=i,two=o.two,parallax=o.parallax,a_thiele_innes=A,b_thiele_innes=B,f_thiele_innes=F,g_thiele_innes=G,semi_major_axis=1.))
    return out
def recovery(star,o,theta,sign,n=60,amp=.85):
    """Gain returned for a real twin whose orbit is a draw from the published errors (lower 5%, median)."""
    d=elements(o,n)
    if d is None:return np.nan,np.nan
    t=star.t;s=1. if sign=='plus' else -1.;th=np.deg2rad(theta)
    X=star.split(doppler(o,t)+s*KAPPA*o.two*relative(o,t,th))
    Z,w=nuisance(star);_,r,A=slope(star.y,X[:,None],Z,w);q=np.sqrt(w*r);pin=np.linalg.pinv(A*q[:,None])[0]
    out=[pin@(q*star.split(np.sqrt(amp)*(doppler(m,t)+s*KAPPA*o.two*relative(m,t,th)))) for m in d]
    return float(np.quantile(out,.05)),float(np.median(out))
def anywidth(star,o,theta,sign,nboot=400,amp=.85):
    """Width changes beyond the noise, over those expected of a twin at any phase (amplitude ratio and 95% range)."""
    t=star.t;s=1. if sign=='plus' else -1.;Z,w=nuisance(star)
    x=star.split(np.sqrt(amp)*(doppler(o,t)+s*KAPPA*o.two*relative(o,t,np.deg2rad(theta))))
    q=np.sqrt(w);H=lambda v:v-Z@np.linalg.lstsq(Z*q[:,None],v*q,rcond=1e-9)[0]
    r=H(star.y);m=np.median(r*q);c=5*max(1.,1.4826*np.median(abs(r*q-m)))/q;r=np.clip(r,-c,c);x=H(x)
    V=w*(r*r-star.ey**2*max(.2,1-Z.shape[1]/len(t)));X=w*x*x
    k=np.random.default_rng(6).integers(0,len(t),(nboot,len(t)));f=lambda a:np.sign(a)*np.sqrt(abs(a));u=V[k].sum(1)/X[k].sum(1)
    return float(f(V.sum()/X.sum())),float(f(np.quantile(u,.025))),float(f(np.quantile(u,.975)))
def spectral(star,o,theta):
    """Fixed spectral labels: twin, cleared, undecided or uncovered."""
    q=gains(star,o,theta);q['rec05'],q['rec50']=recovery(star,o,theta,q['sign'])
    q['any'],q['any_lo'],q['any_hi']=anywidth(star,o,theta,q['sign']);q['z']=q['best']/q['e_best'];q['covered']=bool(q['n']>=12 and q['days']>=8)
    top=max(q[s]+3*q['e_'+s] for s in ('plus','minus'))
    q['verdict']='uncovered' if not q['covered'] else 'twin' if (q['best']>.3 and q['z']>=4.) else 'cleared' if (top<.4 and (q['rec05']>=.5 or q['any_hi']<.5)) else 'undecided'
    return q
