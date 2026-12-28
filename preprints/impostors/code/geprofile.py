"""An orbit-synchronous width test for Gaia exoplanet candidates. No spectrum labels."""
from pathlib import Path
import numpy as np,pandas as pd,sys,io
from astropy.io import fits
from zipfile import ZipFile
from scipy import stats
from functools import lru_cache
from impostors.lsf_release import LSFLibrary
D=Path('impostors')
T=365.25
def hosts():
    h=pd.read_csv(D/'keys.csv').merge(pd.read_csv(D/'sources.csv')[['source_id','phot_g_mean_mag','bp_rp']])
    o=pd.read_csv(D/'orbit.csv')
    m=pd.read_csv(D/'mass.csv')[['source_id','m1']]
    d=h.merge(o[o.solution_type=='OrbitalAlternative']).merge(m,how='left')
    assert len(d)==len(h) and d.source_id.is_unique
    mass=d.m1.fillna(pd.Series(np.where(d.bp_rp>1.8,.45,1.05),index=d.index))
    d['two']=(2.*mass*(d.period/T)**2)**(1./3.)*d.parallax
    return d.set_index('source_id')
def relative(o,t,w):
    # barycentric time t in Julian years relative to J2017.5
    M=2.*np.pi*((np.asarray(t)*T-o.t_periastron)/o.period%1.)
    e=o.eccentricity
    E=M+np.sign(np.sin(M))*.85*e
    for _ in range(12):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-10
    x=np.cos(E)-e;y=np.sin(E)*np.sqrt(1.-e**2)
    a=o.semi_major_axis
    u=(o.b_thiele_innes*x+o.g_thiele_innes*y)/a
    v=(o.a_thiele_innes*x+o.f_thiele_innes*y)/a
    return u*np.sin(w)+v*np.cos(w)
def gen(tab):
    for u in tab:
        if u['g_class']>2:continue
        tid=int(u['transit_id'])
        row=int(u['ccd_row'])
        fov=1+((tid>>15)&3);ac=tid&4095
        sec=((tid>>17)&0x000003FFFFFFFFFF)*.0002048
        rev=sec/21600.;t=2015.+(rev-1717.6256)/1461.
        if rev<1317.:continue
        nx=np.asarray(u['n_samp_al'],int);ny=np.asarray(u['n_samp_ac'],int)
        if len(nx)!=10 or len(ny)!=10:continue
        pos=108 if u['g_class']<2 else 12
        if nx[1]*ny[1]!=pos:continue
        n=12 if pos==108 else 1
        a=np.asarray(u['af19_samples'],float)
        for j in range(2,10 if row!=4 else 9):
            if nx[j]!=18 or ny[j]!=n:continue
            i=pos+(j-2)*18*n
            y=a[i:i+18*n]
            if len(y)!=18*n or not np.isfinite(y).all():continue
            flags=int(u['ccd_proc_flags'][j]);stat=int(u['ccd_proc_flags'][10+j])
            gate=int(u['gates'][j])
            if gate&240 or flags&1023 or stat&56:continue
            theta=float(u['scan_pos_angle'][j]);pitch=float(u['sample_size_al'][j])
            if not np.isfinite(theta) or not abs(pitch-58.9)<.1:continue
            y=y.reshape(18,n)
            prof=y.sum(axis=1)
            if not (2<np.argmax(prof)<15):continue
            sky=np.median(prof[[0,1,-1,-2]])
            flux=(prof-sky).sum()
            if not (1.e4<flux<3.e6):continue
            cen=(np.arange(n)@y.sum(axis=0))/y.sum()-(n-1)*.5
            v=tid,t,row,fov,ac,j,n,theta,pitch,gate,flags,stat,sky,flux,cen,float(u['sample_pos_al'][j])
            yield v,prof
@lru_cache(maxsize=2)
def lib(k):return LSFLibrary(D/('gaia_dr4_empirical_lsf_'+k+'.fits'))
def star(o,tab):
    L=lib('bright' if o.phot_g_mean_mag<11. else 'faint')
    A=list(gen(tab))
    if not A:raise ValueError(('no profiles',o.key))
    g,p=zip(*A)
    v=pd.DataFrame(g,columns='tid year row fov ac strip n theta pitch gate flags stat sky flux acmid start'.split())
    y=np.array(p)
    w=np.deg2rad(v.theta.to_numpy())
    v['u']=relative(o,v.year.to_numpy()-2017.5,w)
    v['sig2']=.25*(v.u*o.two)**2
    v['source_id']=o.name;v['key']=o.key
    def phase(y):return (-np.angle(np.fft.rfft(y,axis=1)[:,1])*18./(2.*np.pi))%18.
    phi=phase(y); pitch=v.pitch.to_numpy()
    v['center']=phi
    v['cenres']=phi*pitch+v.start.to_numpy()
    # Sample the external continuous single-star library at the same phase.
    model=np.array([L.profile(d.fov,d.row,d.strip,d.gate,d.year,o.bp_rp) for d in v.itertuples(index=False)])
    dx=np.arange(18)[None,:]-phi[:,None]
    for _ in range(3):
        q=np.stack([np.interp(u,p0,m,left=0.,right=0.) for u,p0,m in zip(dx*pitch[:,None],[L.x]*len(y),model)])
        dx=dx+(phase(q)-phi)[:,None]
    v['mismatch']=phase(q)-phi
    def logamp(x):
        return np.log(abs(np.fft.rfft(x,axis=1)))
    r=logamp(y);z=logamp(q)
    v['err']=np.sqrt(1.e5/v.flux)
    for j,k in [(1,2),(1,3),(1,4),(1,5),(2,4),(2,5),(3,5),(2,6)]:
        c=2.*(pitch*18./(2.*np.pi))**2/(k*k-j*j)
        v[f'b{j}{k}']=c*(z[:,j]-z[:,k])
        v[f'w{j}{k}']=c*(r[:,j]-r[:,k])-v[f'b{j}{k}']
    return v
def sample(files):
    d=hosts()
    for path in files:
        with ZipFile(path) as ar:
            for name in ar.namelist():
                if not name.endswith('.fits'):continue
                sid=int(name.split('_')[-1].split('.')[0])
                with fits.open(io.BytesIO(ar.read(name)),memmap=False) as t:
                    u=star(d.loc[sid],t[1].data)
                print(d.loc[sid,'key'],len(u),u.tid.nunique(),int(u.n.median()),flush=True)
                yield u
def run(files,name):
    q=pd.concat(sample(files),ignore_index=True)
    q.to_csv(D/(name+'-measure.csv.gz'),index=False)
    return q
if __name__=="__main__":
    if 'first' in sys.argv:
        t=run([D/'epoch/hosts-00.zip'],'pilot')
        for k,r in t.groupby('key'):
            print(k,r.gate.value_counts().to_dict(),flush=True)
            print(r[['center','cenres','flux','mismatch','w13','w14','w25','sig2']].quantile([.01,.5,.99]).round(3))
            u=r.groupby('tid').median(numeric_only=True)
            print('regression before correcting for the instrument')
            for j in [12,13,14,15,24,25,35,26]:
                a=stats.linregress(u.sig2,u['w'+str(j)])
                print(j,round(a.slope,3),round(a.stderr,3),round(a.rvalue,3))
    if 'all' in sys.argv:run(sorted((D/'epoch').glob('hosts-*.zip')),'hosts')
