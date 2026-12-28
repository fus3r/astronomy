from state import *
def vector(year):
 f=Path(f'tessvec{year}.txt')
 if not f.exists():
  a,b={21:('2021-09-10','2021-12-30'),25:('2025-03-01','2025-08-01')}[year]
  u='https://ssd.jpl.nasa.gov/api/horizons.api'
  q=dict(COMMAND='-95',CENTER='500@10',EPHEM_TYPE='VECTORS',START_TIME=a,STOP_TIME=b,STEP_SIZE='3 h',VEC_TABLE='2',OUT_UNITS='AU-D',REF_PLANE='FRAME',REF_SYSTEM='ICRF',VEC_CORR='NONE',CSV_FORMAT='YES',OBJ_DATA='NO')
  r=requests.get(u,params={k:f"'{v}'" for k,v in q.items()}|{'format':'text'},timeout=40)
  r.raise_for_status()
  assert '$$SOE' in r.text and 'TESS' in r.text[:600]
  f.write_text(r.text)
 raw=f.read_text().split('$$SOE')[1].split('$$EOE')[0]
 a=np.loadtxt(io.StringIO(raw),delimiter=',',usecols=(0,2,3,4,5,6,7))
 return CubicHermiteSpline(a[:,0],a[:,1:4],a[:,4:],extrapolate=False)
if __name__=='__main__':
 for y in [21,25]:
  x=vector(y)
  print(y,x.x.min(),x.x.max())
