"""Fetch epoch spectra for survey stars, a few requests at a time. usage: rvsget.py workers per_request [ids file]"""
from fullget import *
import fullget
RV=D/'rvs'/'survey';RV.mkdir(parents=True,exist_ok=True)
def have():
    s=set()
    for f in RV.glob('*.json'):s|=set(json.loads(f.read_text())['sources'])
    return s
def fetch(ids,name):
    r=requests.post(URL,data=dict(ID=','.join(map(str,ids)),RELEASE='Gaia DR4',VALID_DATA='false',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='fits',RETRIEVAL_TYPE='EPOCH_SPECTRUM_RVS',USE_ZIP_ALWAYS='true'),timeout=(60,900))
    if r.status_code in (403,429):stop.set();say('ARCHIVE REFUSED',r.status_code);raise SystemExit
    r.raise_for_status()
    if r.content[:2]!=b'PK':raise ValueError('not a zip: '+r.text[:120].replace('\n',' '))
    with ZipFile(io.BytesIO(r.content)) as z:
        if z.testzip() is not None:raise ValueError('bad zip')
        n=len(z.namelist())
    (RV/(name+'.zip')).write_bytes(r.content)
    (RV/(name+'.json')).write_text(json.dumps(dict(sources=list(map(int,ids)),spectra=n,utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))))
    return n
def work(q):
    while not stop.is_set():
        try:k,ids=q.get_nowait()
        except queue.Empty:return
        for a in range(4):
            t0=time.time()
            try:say('rvs',k,len(ids),'stars',fetch(ids,k),'spectra',round(time.time()-t0),'s');break
            except SystemExit:return
            except Exception as e:say('miss',k,a,type(e).__name__,str(e)[:100]);time.sleep(20*(a+1))
        time.sleep(1.)
if __name__=="__main__":
    workers,size=int(sys.argv[1]),int(sys.argv[2])
    if len(sys.argv)>3:ids=[int(x) for x in Path(sys.argv[3]).read_text().split()];tag=Path(sys.argv[3]).stem
    else:
        p=pd.read_csv(D/'rvs-power.csv');first=['Gaia-ASOI-00027','Gaia-ASOI-00623','Gaia-ASOI-00839','Gaia-ASOI-00894']
        ids=p[p.key.isin(first)].source_id.tolist()+p[(p.e_pred<.2)&~p.key.isin(first)].source_id.tolist();tag='p'
    done=have();ids=[i for i in ids if i not in done];say('to fetch',len(ids))
    q=queue.Queue();base=len(list(RV.glob(tag+'*.zip')))
    for j in range(0,len(ids),size):q.put((f'{tag}{base+j//size:04}',ids[j:j+size]))
    ts=[threading.Thread(target=work,args=(q,)) for _ in range(workers)]
    for t in ts:t.start();time.sleep(2)
    for t in ts:t.join()
    say('finished',len(have()))
