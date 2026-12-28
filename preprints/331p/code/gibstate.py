"""Reference orbit of the main body and perturbing planets. No secondary solutions."""
from pathlib import Path
import numpy as np,pandas as pd,requests,io,time,re,sys
from scipy.interpolate import CubicHermiteSpline
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
root=Path('gibbs');root.mkdir(exist_ok=True)
def ephemeris(target='331P',cmd='DES=331P;CAP;NOFRAG;',step=3):
    f=root/f'{target}-vectors.csv.gz'
    if not f.exists():
        pars=dict(COMMAND=cmd,CENTER='500@10',EPHEM_TYPE='VECTORS',START_TIME='2009-01-01',STOP_TIME='2027-07-01',STEP_SIZE=f'{step} d',VEC_TABLE='2',OUT_UNITS='AU-D',REF_PLANE='FRAME',REF_SYSTEM='ICRF',VEC_CORR='NONE',CSV_FORMAT='YES',OBJ_DATA='NO')
        r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params={k:f"'{v}'" for k,v in pars.items()}|{'format':'text'},timeout=120)
        print(target,r.status_code,len(r.content),r.text[:384],flush=True)
        r.raise_for_status()
        if '$$SOE' not in r.text:raise ValueError(r.text[:930])
        (root/(target+'-info.txt')).write_text(r.text.split('$$SOE')[0])
        raw=r.text.split('$$SOE')[1].split('$$EOE')[0]
        a=np.loadtxt(io.StringIO(raw),delimiter=',',usecols=(0,2,3,4,5,6,7))
        np.savetxt(f,a,delimiter=',',header='JDTDB,x,y,z,vx,vy,vz',comments='')
        time.sleep(1.)
    a=np.loadtxt(f,delimiter=',',skiprows=1)
    return CubicHermiteSpline(a[:,0],a[:,1:4],a[:,4:],extrapolate=False)
bodies={'jupiter':('5',5),'saturn':('6',6),'mars':('4',3),'venus':('2',2),'earth':('399',2),'uranus':('7',8),'neptune':('8',8),'mercury':('1',1)}
def positions():
    f=root/'2210.01432.txt'
    r=[]
    for line in f.read_text().splitlines():
        if not re.match(r'\s*201[5678] [A-Z][a-z]{2} \d{1,2}\.\d{6} ',line):continue
        y,m,d,*t=line.strip().split()
        assert len(t) in [16,32],line
        ts=Time.strptime(f'{y} {m} {int(float(d))}','%Y %b %d',scale='utc').jd+float(d)%1
        row=dict(jd=ts,utc=Time(ts,format='jd').isot)
        for id,k in enumerate('PABC'):
            if len(t)<8*id+8:continue
            u=t[8*id:8*id+8]
            a,b,c,i,j,z,e,h=map(float,u)
            row[k+'ra']=15.*(a+b/60.+c/3600.)
            row[k+'dec']=np.sign(i)*(abs(i)+j/60.+z/3600.)
            row[k+'era']=e;row[k+'edec']=h
        r.append(row)
    q=pd.DataFrame(r)
    print(len(q),q.Bra.notna().sum(),q.utc.iloc[-1])
    q.to_csv(root/'hui.csv',index=False)
if __name__=="__main__":
    if 'parse' in sys.argv:positions()
    if 'state' in sys.argv:
        ephemeris()
        for name,(id_,step) in bodies.items():ephemeris(name,id_,step)
