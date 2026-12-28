"""Fetch complete Gaia DR4 epoch images for the frozen survey list, a few requests at a time.

The per-source FITS product cuts af19_samples to the length of the first row. The
DATAMODEL_GAIA product (one table per request) keeps every sample, so use that.
Order of acquisition: cool stars first, then catalogue candidates, then the frozen order.
"""
import io,sys,time,threading,queue,json
from pathlib import Path
from zipfile import ZipFile
import requests,numpy as np,pandas as pd
D=Path(__file__).resolve().parent/'impostors'
OUT=D/'full'
URL='https://gea.esac.esa.int/data-server/data'
stop=threading.Event();lock=threading.Lock()
def say(*a):
    with lock:print(time.strftime('%H:%M:%S',time.gmtime()),*a,flush=True)
def order():
    t=pd.read_csv(D/'combined.csv',low_memory=False).drop_duplicates('source_id')
    d=pd.read_csv(D/'survey-list.csv').merge(t[['source_id','bp_rp','phot_g_mean_mag','two','p_dark']],on='source_id')
    cool=d.bp_rp>1.8
    d['tier']=np.select([cool&(d.two>=8)&(d.phot_g_mean_mag<15),cool,d.population.isin(['K','M']),d.population=='D'],[0,1,2,3],4)
    return d.sort_values(['tier','priority','order_random']).source_id.tolist()
def have():
    s=set()
    for f in OUT.glob('*.json'):s|=set(json.loads(f.read_text())['sources'])
    return s
def fetch(ids,name,product='EPOCH_IMAGE'):
    r=requests.post(URL,data=dict(ID=','.join(map(str,ids)),RELEASE='Gaia DR4',VALID_DATA='false',DATA_STRUCTURE='DATAMODEL_GAIA',
        FORMAT='fits',RETRIEVAL_TYPE=product,USE_ZIP_ALWAYS='true'),timeout=(60,900))
    if r.status_code in (403,429):
        stop.set();say('ARCHIVE REFUSED',r.status_code,r.headers.get('Retry-After'));raise SystemExit
    r.raise_for_status()
    if r.content[:2]!=b'PK':raise ValueError('not a zip: '+r.text[:120].replace('\n',' '))
    with ZipFile(io.BytesIO(r.content)) as z:
        if z.testzip() is not None:raise ValueError('bad zip')
        n=len(z.namelist())
        if n==0:raise ValueError('empty zip')
    (OUT/(name+'.zip')).write_bytes(r.content)
    (OUT/(name+'.json')).write_text(json.dumps(dict(sources=list(map(int,ids)),bytes=len(r.content),utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))))
    return len(r.content)
def worker(q,prefix):
    while not stop.is_set():
        try:k,ids=q.get_nowait()
        except queue.Empty:return
        if prefix!='s':
            done=have();ids=[i for i in ids if i not in done]
            if not ids:continue
        for attempt in range(4):
            t0=time.time()
            try:
                n=fetch(ids,f'{prefix}{k:04}')
                say(prefix,k,len(ids),'stars',n//1000,'kB',round(time.time()-t0,1),'s');break
            except SystemExit:return
            except Exception as e:
                say('miss',k,attempt,type(e).__name__,str(e)[:110]);time.sleep(20*(attempt+1))
        time.sleep(1.)
def run(ids,prefix,workers,size):
    done=have();todo=[i for i in ids if i not in done]
    say('to fetch',len(todo),'already have',len(done))
    q=queue.Queue()
    base=len(list(OUT.glob(prefix+'*.zip')))
    for j in range(0,len(todo),size):q.put((base+j//size,todo[j:j+size]))
    ts=[threading.Thread(target=worker,args=(q,prefix)) for _ in range(workers)]
    for t in ts:t.start();time.sleep(2.)
    for t in ts:t.join()
    say('finished',prefix,'have',len(have()))
if __name__=="__main__":
    # 's' walks the priority list from the front, 'r' from the back; 'r' skips anything already on disk.
    if 'reverse' in sys.argv:run(order()[::-1],'r',int(sys.argv[1]),int(sys.argv[2]))
    else:run(order(),'s',int(sys.argv[1]),int(sys.argv[2]))
