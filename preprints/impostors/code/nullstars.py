"""Check 4: random stars read against orbits of survey stars of similar brightness."""
from gedecide import *
from gemock import rows as mirror_rows,star_at
from fullscore import orbits,pick,Orbit,geometry
from concurrent.futures import ProcessPoolExecutor
import warnings; warnings.filterwarnings('ignore')
RAW=D/'raw-comparison'
def one(job):
    sid,c,h,orb=job
    path=RAW/f'{sid}.csv.gz'
    if path.exists():w=pd.read_csv(path)
    else:
        try:w=star_at(c,h)
        except ValueError as e:
            if e.args[0][0]!='no profiles':raise
            return []
        w.to_csv(path,index=False)
    v0=selection(w)
    if v0.tid.nunique()<10:return []
    out=[]
    for a in orb:
        o=Orbit(a);q,_=decide(geometry(v0,o),o)
        out.append(dict(star=sid,orbit=o.key,population=o.population,two=o.two,G=c.g,cls=c.cls,rho=c.rho,**{k:q[k] for k in ['gain','se','rec05','any','any_lo','any_hi','twin_rms','wide','covered','verdict']}))
    return out
if __name__=="__main__":
    RAW.mkdir(exist_ok=True)
    d=pd.read_csv(D/'mar-comparison.csv',dtype={'tile':str}).set_index('source_id')
    t=orbits();t=t[t.main].reset_index(drop=True);H=hosts().iloc[0].copy();H.key='unused'
    rng=np.random.default_rng(271228);jobs=[]
    for sid,c in d.iterrows():
        if not (D/'mirror'/f'{sid}.parquet').exists():continue
        near=np.flatnonzero(abs(t.phot_g_mean_mag-c.g)<1.)
        if len(near)<40:near=np.argsort(abs(t.phot_g_mean_mag.to_numpy()-c.g))[:80]
        k=rng.choice(near,40,replace=False)
        jobs.append((sid,c,H,[pick(r) for r in t.iloc[k].itertuples(index=False)]))
    print('stars',len(jobs),flush=True)
    with ProcessPoolExecutor(6) as ex:rows=[r for z in ex.map(one,jobs,chunksize=2) for r in z]
    q=pd.DataFrame(rows);q.to_csv(D/'null-stars.csv',index=False)
    print('measurable',q.star.nunique(),'pairings',len(q));print(d.cls.value_counts().to_dict())
    print(pd.crosstab(q.cls,q.verdict));w=q[q.wide];print('wide');print(pd.crosstab(w.cls,w.verdict))
    c=q[q.covered];print('strong rate',round((c.verdict.isin(['twin','other'])).mean(),4),'stars involved',c[c.verdict.isin(['twin','other'])].star.nunique())
