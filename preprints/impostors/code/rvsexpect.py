"""Doppler-only gain expected of a real pair whose orbit is a draw from the published errors.
Written after seeing the first survey values. It changes no label. Usage: rvsexpect.py [workers]"""
from rvsscore import *
from rvsdev import load,glob,R
from gefit import hosts
AMP=.85
def expect(star,o,theta,n=60):
    d=elements(o,n)
    if d is None:return None
    t=star.t;x=star.split(doppler(o,t));Z,w=nuisance(star);_,r,A=slope(star.y,x[:,None],Z,w)
    q=np.sqrt(w*r);pin=np.linalg.pinv(A*q[:,None])[0]
    return [float(pin@(q*star.split(np.sqrt(AMP)*doppler(m,t)))) for m in d]
def star_of(job):
    kind,path,o=job;o=pd.Series(o);sid=int(o['source_id'])
    if kind=='survey':
        w=pd.read_csv(WIN/f'{sid}.csv.gz',usecols=['tid','theta']).groupby('tid').theta.mean();z=load_one(path,sid)
    else:w,z=path
    s=Star(*z);th,m=angles(s,w);s=cut(s,m);g=gains(s,o,th[m]);e=expect(s,o,th[m])
    return dict(set=kind,key=o.key,source_id=sid,doppler=g['doppler'],e=g['e_doppler'],n=g['n'],vrms=g['vrms'],draws=e)
if __name__=="__main__":
    t=orbits();t=t[t.main].set_index('source_id',drop=False);jobs=[]
    lab={int(p.stem):json.loads(p.read_text()).get('verdict') for p in (D/'full'/'results').glob('*.json')}
    for f in sorted(RV.glob('*.json')):
        for sid in json.loads(f.read_text())['sources']:
            if lab.get(sid)=='twin' and (OUT/f'{sid}.json').exists() and sid in t.index and json.loads((OUT/f'{sid}.json').read_text()).get('verdict') in ('twin','cleared','undecided'):jobs.append(('survey',f.with_suffix('.zip'),t.loc[sid].to_dict()))
    h=hosts();v=pd.read_csv(D/'cool-validation.csv').set_index('key');dbl=set(v[v.sb2.astype(bool)].index)
    m=pd.concat([pd.read_csv(D/f,usecols=['source_id','tid','theta']) for f in ['cool-measure.csv.gz','recovered-measure.csv.gz','hosts-measure.csv.gz']]).groupby(['source_id','tid']).theta.mean()
    for sid,z in load(sorted(glob.glob(str(R/'cool-spec-*.zip')))).items():
        o=h.loc[sid].copy();o['source_id']=sid
        if o.key in dbl:jobs.append(('keck',(m.loc[sid],z),o.to_dict()))
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 5) as ex:a=pd.DataFrame(ex.map(star_of,jobs))
    a=a[a.draws.notna()&np.isfinite(a.e)&(a.e>0)]
    a['expected']=a.draws.map(np.median);a['lo']=a.draws.map(lambda x:np.quantile(x,.16));a['hi']=a.draws.map(lambda x:np.quantile(x,.84))
    print(a.drop(columns='draws').sort_values(['set','e']).round(2).to_string(index=False))
    for k,g in a.groupby('set'):
        for lim in (9.,.5):
            b=g[g.e<lim];w=1/b.e**2
            if len(b)<2:continue
            P=np.stack(b.draws.to_numpy());E=(P*w.to_numpy()[:,None]).sum(0)/w.sum()
            print(k,'error below',lim,'n',len(b),'observed %.3f +- %.3f'%((w*b.doppler).sum()/w.sum(),w.sum()**-.5),'expected for pairs %.3f (%.3f to %.3f)'%(np.median(E),*np.quantile(E,[.05,.95])))
    a.drop(columns='draws').to_csv(D/'rvs-expected.csv',index=False)
