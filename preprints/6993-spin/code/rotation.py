"""Light-time-corrected multi-apparition analysis."""
from state import *
from astropy.coordinates import get_body_barycentric
from scipy.optimize import least_squares
from scipy.signal import find_peaks
def phase(alpha,G=.22):
 a=np.tan(alpha*.5)
 return -2.5*np.log10((1-G)*np.exp(-3.33*a**.63)+G*np.exp(-1.87*a**1.22))
def eclip(v):
 ob=np.radians(23.43929)
 return v@np.array([[1.,0.,0.],[0.,np.cos(ob),-np.sin(ob)],[0.,np.sin(ob),np.cos(ob)]])
def record(jd,mag,sig,band,obs=None,stem=''):
 t,rh,delta,alpha,s,e=geometry(np.asarray(jd),obs)
 f=eclip(unit(s+e))
 ar,dr=np.arctan2(-e[:,1],-e[:,0])%(2*np.pi),np.arcsin(-e[:,2])
 return pd.DataFrame(dict(jd=jd,t=t,rh=rh,delta=delta,alpha=alpha,x=f[:,0],y=f[:,1],z=f[:,2],s1=s[:,0],s2=s[:,1],s3=s[:,2],e1=e[:,0],e2=e[:,1],e3=e[:,2],
      ra=np.degrees(ar),dec=np.degrees(dr),band=band,obs=mag,sig=sig,source=stem,H=mag-5*np.log10(rh*delta)-phase(alpha),date=[i[:10] for i in Time(jd,format='jd').iso]))
def data():
 z=pd.read_csv('../6993-sso.csv');z.columns=[k.split(':')[-1] for k in z]
 z=z[z.jd<2461400.5]
 # Midpoint of 30-second exposure, correcting station location from the actual source coordinates is negligible for rotation.
 a=record(z.jd.to_numpy()+15/86400,z.magpsf.to_numpy(),z.sigmapsf.to_numpy(),np.where(z.fid==1,'g','r'),stem='ZTF')
 a['candid']=z.candid.to_numpy().astype(str)
 a['distance']=z.distnr.to_numpy()
 a['chip']=z.rcid.to_numpy()
 a['poserr']=np.hypot(((z.ra.to_numpy()-a.ra+180)%360-180)*np.cos(np.deg2rad(a.dec)),z.dec.to_numpy()-a.dec)*3600
 q=pd.read_csv("gaiaobs.csv")
 g=q.groupby('transit_id').mean(numeric_only=True);v=g[['x_gaia','y_gaia','z_gaia']].to_numpy()
 j=g.epoch_utc.to_numpy()+2455197.5
 sun=get_body_barycentric('sun',Time(j,format='jd',scale='utc')).xyz.value.T
 b=record(j,g.g_mag.to_numpy(),(1.08574*g.g_flux_error/g.g_flux).to_numpy(),'G',v-sun,'Gaia')
 b['poserr']=np.hypot(((g.ra.to_numpy()-b.ra+180)%360-180)*np.cos(np.deg2rad(b.dec)),g.dec.to_numpy()-b.dec)*3600
 b['candid']=g.index.to_numpy().astype(str)
 b['reduction_check']=g.g_mag_reduced.values-(b.obs-5*np.log10(b.rh*b.delta))
 b['phase_check']=np.rad2deg(g.phase_angle.values-b.alpha)
 c=pd.concat([a,b],ignore_index=True).sort_values('jd').reset_index(drop=True)
 c['year']=c.date.str[:4]
 return c
def select(d):
 # no clipping on rotational phase
 return d[(d.sig<.16)&(abs(d.H-d.band.map(dict(g=12.8,r=12.2,G=12.25)))<1.)&((d.source=='Gaia')|(d.poserr<4.2))].copy()
def approx(d):
 from astropy.timeseries import LombScargle
 t=d.t.to_numpy()-2461000.
 phase0=np.arctan2(d.y.to_numpy(),d.x.to_numpy())/(2*np.pi)
 y=d.H-d.groupby('band').H.transform('median')
 err=np.hypot(d.sig,np.where(d.band=='G',.025,.035))
 freq=np.linspace(24/3.92,24/3.875,28000)
 for sign in [0,1,-1]:
  sp=LombScargle(t-sign*phase0/(24/3.897),y,err)
  p=sp.power(2*freq)
  ii=find_peaks(p)[0]
  keep=ii[np.argsort(-p[ii])[:10]]
  print(sign,'peaks',[(round(float(24/freq[i]),7),round(float(p[i]),3)) for i in keep])
if __name__=='__main__':
 c=data()
 c.to_csv('photometry.csv',index=False)
 print(c.groupby(['source','band'])[['H','poserr','phase_check','reduction_check']].agg(['min','median','max']).round(5).to_string())
 d=select(c)
 print(len(c),len(d))
 print(d.groupby(['year','band']).H.agg(['size','min','median','max']).round(3).to_string())
 approx(d[d.year<'2026'])

