"""How often a wrong orbit passes the naming rule: twin, gain above 0.4 on both telescopes, above 3 sigma in the extended fit.
Random stars with survey orbits, and survey stars on scrambled copies of their own orbit. usage: namecheck.py null|survey [workers]"""
from nullstars import *
from fullscore import scrambled
def named(v,o,q):
    if q['verdict']!='twin':return False
    if not analyze(v,o,'extended')[0]['z']>3:return False
    for f in (1,2):
        x=v[v.fov==f]
        if x.tid.nunique()>=10 and not analyze(x,o)[0]['gain']>.4:return False
    return True
def null(job):
    sid,orb=job;v0=selection(pd.read_csv(RAW/f'{sid}.csv.gz'));out=[]
    for a in orb:
        o=Orbit(a);v=geometry(v0,o);q,_=decide(v,o);out.append(dict(star=sid,orbit=o.key,verdict=q['verdict'],named=named(v,o,q),gain=q['gain'],se=q['se'],twin_rms=q['twin_rms']))
    return out
def survey(job):
    sid,a=job;o=Orbit(a);p=D/'full'/'windows'/f'{sid}.csv.gz';v0=selection(pd.read_csv(p))
    if v0.tid.nunique()<10:return []
    v=geometry(v0,o);q,_=decide(v,o);own=q['verdict'];own_named=named(v,o,q);rng=np.random.default_rng([2712,sid%(2**31)]);out=[]
    for k in range(10):
        m=scrambled(o,rng);v=geometry(v0,m);q,_=decide(v,m);out.append(dict(source_id=sid,own=own,own_named=own_named,k=k,verdict=q['verdict'],named=named(v,m,q),G=o.phot_g_mean_mag,twin_rms=q['twin_rms']))
    return out
if __name__=="__main__":
    n=int(sys.argv[2]) if len(sys.argv)>2 else 5;t=orbits();t=t[t.main]
    if sys.argv[1]=='null':
        s=pd.read_csv(D/'null-stars.csv');s=s[s.verdict=='twin'];by=t.set_index('key',drop=False);jobs=[(int(a),[pick(next(by.loc[[k]].itertuples(index=False))) for k in g.orbit]) for a,g in s.groupby('star')]
        with ProcessPoolExecutor(n) as ex:q=pd.DataFrame([r for z in ex.map(null,jobs) for r in z])
        assert (q.verdict=='twin').all();q.to_csv(D/'null-named.csv',index=False);print('twin calls',len(q),'also pass the naming rule',int(q.named.sum()),'on stars',q[q.named].star.nunique())
    else:
        j=[(int(r.source_id),pick(r)) for r in t.itertuples(index=False) if (D/'full'/'windows'/f'{r.source_id}.csv.gz').exists() and (D/'full'/'results'/f'{r.source_id}.json').exists()]
        with ProcessPoolExecutor(n) as ex:q=pd.DataFrame([r for z in ex.map(survey,j,chunksize=6) for r in z])
        q.to_csv(D/'scrambled-named.csv',index=False);c=q[~q.own.isin(['twin','other','suspect'])]
        print('stars',q.source_id.nunique(),'not flagged themselves',c.source_id.nunique(),'orbits',len(c),'twin',int((c.verdict=='twin').sum()),'named',int(c.named.sum()))
        for lab,g in c.groupby(pd.cut(c.G,[0,12,13,14,16,25]),observed=True):print(lab,len(g),'twin %.4f named %.4f'%((g.verdict=='twin').mean(),g.named.mean()))
