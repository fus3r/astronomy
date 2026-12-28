from pathlib import Path
import numpy as np,pandas as pd,requests,io,time
from scipy.interpolate import CubicHermiteSpline
from astropy.time import Time
def ephemeris(id_,step):
 target='target' if id_=='6993;' else 'earth'
 file=Path(target+'-vectors.csv.gz')
 if not file.exists():
  pars=dict(COMMAND=id_,CENTER='500@10',EPHEM_TYPE='VECTORS',START_TIME='2009-01-01',STOP_TIME='2027-07-01',STEP_SIZE=f'{step} d',VEC_TABLE='2',OUT_UNITS='AU-D',REF_PLANE='FRAME',REF_SYSTEM='ICRF',VEC_CORR='NONE',CSV_FORMAT='YES',OBJ_DATA='NO')
  r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params={k:f"'{v}'" for k,v in pars.items()}|{'format':'text'},timeout=120)
  print(target,r.status_code,len(r.content),r.text[:410])
  r.raise_for_status()
  if '$$SOE' not in r.text:raise ValueError(r.text[:900])
  raw=r.text.split('$$SOE')[1].split('$$EOE')[0]
  a=np.loadtxt(io.StringIO(raw),delimiter=',',usecols=(0,2,3,4,5,6,7))
  np.savetxt(file,a,delimiter=',',header='JDTDB,x,y,z,vx,vy,vz',comments='')
  time.sleep(1)
 a=np.loadtxt(file,delimiter=',',skiprows=1)
 return CubicHermiteSpline(a[:,0],a[:,1:4],a[:,4:],extrapolate=False)
orbit=ephemeris('6993;',3)
earth=ephemeris('399',2)
def unit(q):
 return q/np.linalg.norm(q,axis=-1,keepdims=True)
def geometry(jd,observer=None):
 # UTC Julian days at the observer, with finite-distance light time iteration.
 t=Time(jd,format='jd',scale='utc').tdb.jd
 if observer is None:observer=earth(t)
 emit=t
 for _ in range(4):
  x=orbit(emit);v=x-observer
  dist=np.linalg.norm(v,axis=-1)
  emit=t-dist/173.144632674
 rh=np.linalg.norm(x,axis=-1)
 alpha=np.arccos(np.clip(np.sum(unit(x)*unit(v),axis=-1),-1,1))
 return emit,rh,dist,alpha,-unit(x),-unit(v)
if __name__=='__main__':
 from dust import orbit as old
 jd=np.arange(2460990,2461350)
 print(np.max(abs(old(jd)-orbit(jd))))
 m=pd.read_csv('gaiaobs.csv')
 print('gaia g',m.columns)

