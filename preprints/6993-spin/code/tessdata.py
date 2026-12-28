"""Read the moving-object TESScut products, separate pointings."""
from pathlib import Path
import numpy as np,pandas as pd,zipfile,io,sys
from astropy.io import fits
def products(n):
 with zipfile.ZipFile(f'tess{n:02}_17.zip') as z:
  for name in z.namelist():
   if not name.endswith('.fits'): continue
   with fits.open(io.BytesIO(z.read(name))) as h:
    q=h[1].data
    time=(q['TIME']-q['TIMECORR'])+2457000.
    pos=np.column_stack([q['TGT_X'],q['TGT_Y']])
    key=str(n)+'_'+str(h[0].header['CAMERA'])+'_'+str(h[0].header['CCD'])+'_'+str(int(time[0]-2457000))
    c=h[1].header['TIMEDEL']
    yield key,time,pos,q,c
def basepos(t,p,c):
 # Horizontal and vertical *integer* steps from relative pixel offsets.
 d=np.diff(p,axis=0);dt=np.diff(t)/c
 w=d-np.round(d)
 good=(abs(dt-1)<.01)
 w[~good]=np.column_stack([np.interp(t[:-1][~good],t[:-1][good],a[good])*dt[~good] for a in w.T])
 return np.vstack([np.zeros((1,2),int),np.cumsum(np.rint(w-d),axis=0).astype(int)])
if __name__=='__main__':
 for n in sys.argv[1:]:
  if not Path(f'tess{n}_17.zip').exists():continue
  for key,t,p,q,c in products(int(n)):
   r=basepos(t,p,c)
   v=np.diff(r+p,axis=0)/(np.diff(t)/c)[:,None]
   print(key,len(q),np.round((t[[0,-1]]-2457000),2),np.round(np.percentile(v,[0,50,100],axis=0),3).tolist(),r.min(0),r.max(0),np.mean(q['QUALITY']==0))
