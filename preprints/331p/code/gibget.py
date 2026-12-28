"""Fetch only the 42 public 331P subarrays from GO-17540."""
from gibgeo import *
from astropy.io import fits
import hashlib
images=root/'images'
images.mkdir(exist_ok=True)
def download(path):
    url='https://mast.stsci.edu/api/v0.1/Download/file'
    # Never leave half a science file as if it were usable.
    with requests.get(url,params={'uri':'mast:HST/product/'+path.name},stream=True,timeout=140) as r:
        if r.status_code in (403,429):raise SystemExit(r.status_code)
        r.raise_for_status()
        tmp=path.with_suffix('.part')
        with tmp.open('wb') as f:
            for buf in r.iter_content(256*1024):f.write(buf)
        assert not tmp.stat().st_size%2880 and tmp.stat().st_size>10000
        assert fits.getheader(tmp)['FILTER']=='F350LP'
        tmp.replace(path)
        time.sleep(.8)
def describe(path,t):
    with fits.open(path) as hd:
        h=hd[0].header
        assert h['FILTER']=='F350LP' and h['ROOTNAME'].lower()==t.obs_id
        geom=h['APERTURE']
        z=hashlib.sha256()
        with path.open('rb') as f:
            for b in iter(lambda:f.read(1024*1024),b''):z.update(b)
        return dict(obs_id=t.obs_id,bytes=path.stat().st_size,sha256=z.hexdigest(),aperture=geom)

def fetch(key):
    d=later()
    q=d[d.visit==key]
    assert len(q) in (28,14) and q.dataRights.eq("PUBLIC").all() and (q.t_max<60506.).all()
    rows=[]
    for i,t in enumerate(q.itertuples(index=False)):
        path=images/(t.obs_id+'_flc.fits')
        print(key,i+1,len(q),t.obs_id,flush=True)
        try:
            if not path.exists():download(path)
            rows.append(describe(path,t))
        except (ValueError,AssertionError,IOError,requests.RequestException) as e:
            print("miss",t.obs_id,type(e).__name__,str(e)[:135],flush=True)
    pd.DataFrame(rows).to_csv(root/(key+'-files.csv'),index=False)
    print("verified",key,len(rows),len(q),flush=True)
if __name__=="__main__":
    for key in sys.argv[1:]:
        assert key in ("if6w01","if6w02")
        fetch(key)
