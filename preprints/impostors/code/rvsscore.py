"""Apply the frozen spectral test to every survey star with spectra and image windows. Resumes."""
from rvstest import *
from rvsdev import angles,cut
from fullscore import orbits
from concurrent.futures import ProcessPoolExecutor
import json,warnings; warnings.filterwarnings('ignore')
RV=D/'rvs'/'survey';OUT=D/'rvs'/'results';WIN=D/'full'/'windows'
def one(job):
    path,o=job;sid=int(o['source_id']);o=pd.Series(o)
    r=dict(source_id=sid,key=o.key)
    try:
        w=pd.read_csv(WIN/f'{sid}.csv.gz',usecols=['tid','theta']).groupby('tid').theta.mean()
        z=load_one(path,sid)
        if z is None:r['verdict']='no spectra'
        else:
            s=Star(*z);a=angles(s,w) if len(s.tid) else None
            if a is None:r['verdict']='no angles'
            else:
                th,m=a;s=cut(s,m);r.update({k:(v.item() if hasattr(v,'item') else v) for k,v in spectral(s,o,th[m]).items()})
    except Exception as e:r.update(verdict='error',error=repr(e)[:200])
    (OUT/f'{sid}.json').write_text(json.dumps(r,default=float));return sid
def load_one(path,sid):
    v=[]
    with ZipFile(path) as z:
        for n in z.namelist():
            m=re.search(r'_(\d+)-(\d+)\.fits$',n)
            if not m or int(m[1])!=sid:continue
            with fits.open(io.BytesIO(z.read(n)),memmap=False) as t:
                d=t[1].data;v.append((int(m[2]),np.array(d['wavelength'],float),np.array(d['flux'],float),np.array(d['flux_error'],float)))
    if len(v)<4:return None
    v.sort(key=lambda x:x[0]>>17);return np.array([x[0] for x in v]),v[0][1],np.stack([x[2] for x in v]),np.stack([x[3] for x in v])
if __name__=="__main__":
    OUT.mkdir(exist_ok=True);t=orbits();t=t[t.main].set_index('source_id',drop=False);done={int(p.stem) for p in OUT.glob('*.json')};jobs=[]
    for f in sorted(RV.glob('*.json')):
        for sid in json.loads(f.read_text())['sources']:
            if sid in done or not (WIN/f'{sid}.csv.gz').exists() or sid not in t.index:continue
            jobs.append((f.with_suffix('.zip'),t.loc[sid].to_dict()))
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 4) as ex:n=len(list(ex.map(one,jobs,chunksize=2)))
    print(pd.Timestamp.now('UTC').strftime('%H:%M:%S'),'spectral',n,'total',len(list(OUT.glob('*.json'))),flush=True)
