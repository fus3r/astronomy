"""Score the frozen survey list from complete images. One result file per star, so runs can resume.

usage: fullscore.py [workers]    scores every downloaded star that has no result yet
"""
from gedecide import *
from concurrent.futures import ProcessPoolExecutor
import json,warnings,os
warnings.filterwarnings('ignore')
FULL=D/'full';WIN=FULL/'windows';RES=FULL/'results'
def orbits():
    t=pd.read_csv(D/'combined.csv',low_memory=False)
    h=pd.read_csv(D/'survey-list.csv')
    t=t.merge(h[['source_id','population','batch','priority']],on='source_id',validate='many_to_one')
    e=pd.read_csv(D/'all-errors.csv',low_memory=False)
    e=e[['source_id','solution_type','period','correlations','t_periastron_error','inclination_error','arg_periastron_error','pos_ascending_node_error']].rename(columns={'period':'p2'})
    t=t.drop(columns=['t_periastron_error']).merge(e,on=['source_id','solution_type'],how='left')
    assert (abs(t.period-t.p2)<1.e-6*t.period).all()
    t['main']=~t.duplicated('source_id')
    return t
USED=['transit_id','g_class','ccd_row','n_samp_al','n_samp_ac','af19_samples','ccd_proc_flags','gates','scan_pos_angle','sample_size_al','sample_pos_al']
def rows_of(a,index):
    # Read column by column. Slicing the table would lose the variable-length arrays.
    cols={k:a[k] for k in USED}
    return [{k:np.array(cols[k][i]) if np.ndim(cols[k][i]) else cols[k][i] for k in USED} for i in index]
def tables():
    """Yield (source_id, rows) for every star in the downloaded files that still needs a result."""
    done={int(p.stem) for p in RES.glob('*.json')};seen=set()
    for path in sorted(FULL.glob('[sr]*.zip')):
        if not path.with_suffix('.json').exists():continue
        ids=set(json.loads(path.with_suffix('.json').read_text())['sources'])
        if ids<=(done|seen):continue
        with ZipFile(path) as ar:
            for name in ar.namelist():
                if not name.endswith('.fits'):continue
                with fits.open(io.BytesIO(ar.read(name)),memmap=False) as t:
                    a=t[1].data
                    s=np.asarray(a['source_id'])
                    for sid in np.unique(s):
                        sid=int(sid)
                        if sid in done or sid in seen or sid not in ids:continue
                        seen.add(sid)
                        yield sid,rows_of(a,np.flatnonzero(s==sid))
def pick(o):return {k:getattr(o,k) for k in o._fields}
class Orbit:
    def __init__(self,d):self.__dict__.update(d)
def geometry(v,o):
    v=v.copy();v['u']=relative(o,v.year.to_numpy()-2017.5,np.deg2rad(v.theta.to_numpy()));v['sig2']=.25*(v.u*o.two)**2
    return v
def scrambled(o,rng):
    """Same period, shape and scale. Random phase and random direction on the sky."""
    q=Orbit(o.__dict__);q.t_periastron=o.t_periastron+rng.uniform(0,1)*o.period
    s=rng.uniform(0,np.pi);A,B,F,G=o.a_thiele_innes,o.b_thiele_innes,o.f_thiele_innes,o.g_thiele_innes
    q.a_thiele_innes,q.b_thiele_innes=A*np.cos(s)-B*np.sin(s),A*np.sin(s)+B*np.cos(s)
    q.f_thiele_innes,q.g_thiele_innes=F*np.cos(s)-G*np.sin(s),F*np.sin(s)+G*np.cos(s)
    return q
def injected(v,o,rng):
    """Add a real twin on an orbit drawn from the published errors to the measured widths."""
    d=draws(o,n=1,seed=int(rng.integers(1,2**31)))
    if d is None:return None
    band=choose(o);u=path(v.year.to_numpy()[None,:]-2017.5,np.deg2rad(v.theta.to_numpy())[None,:],*d)[0]
    pitch=v.pitch.to_numpy();c=power(band,pitch)
    y=measure(v,band)+response(o.two*u,pitch,band,amp=SENS_AMP)
    v=v.copy();v['w'+band]=-c*np.log1p(-np.minimum(y/c,.98))
    return v
KEEP=['gain','se','z','lmin','lmax','days','eff','nscan','n','rms','band','covered','strong','rec05','rec50','any','any_lo','any_hi','twin_rms','transit_rms','wide','verdict','score','rel','minus','plus']
def small(q,**k):return {a:(q[a].item() if hasattr(q[a],'item') else q[a]) for a in KEEP}|k
def one(job):
    sid,rows,orb=job
    main=Orbit(orb[0]);out=dict(source_id=sid,key=main.key,population=main.population,ntrans=len(rows),utc=pd.Timestamp.now('UTC').isoformat())
    h=pd.Series(orb[0]);h.name=sid
    try:
        w=star(h,rows)
        w.to_csv(WIN/f'{sid}.csv.gz',index=False)
        v0=selection(w)
        out['usable']=int(v0.tid.nunique())
        if out['usable']<10:out['verdict']='unmeasured'
        else:
            rng=np.random.default_rng([2712,sid%(2**31)])
            v=geometry(v0,main);q,_=decide(v,main)
            out['main']=small(q,solution_type=main.solution_type);out['verdict']=q['verdict']
            out['modes']={m:small_mode(analyze(v,main,m)[0]) for m in ['simple','extended','angle']}
            out['parts']={}
            for tag,sel in [('one',v.fov==1),('two',v.fov==2),('early',v.year<2017.5),('late',v.year>=2017.5)]:
                if v[sel].tid.nunique()>=10:out['parts'][tag]=small_mode(analyze(v[sel],main)[0])
            out['alternates']=[]
            for a in orb[1:]:
                a=Orbit(a);q2,_=decide(geometry(v0,a),a);out['alternates'].append(small(q2,solution_type=a.solution_type,period=a.period))
            out['scrambled']=[]
            for k in range(10):
                s=scrambled(main,rng);qs,_=decide(geometry(v0,s),s);out['scrambled'].append([qs['verdict'],round(float(qs['gain']),3),round(float(qs['se']),3)])
            out['injected']=[]
            if q['verdict'] in ('cleared','cleared+'):
                for k in range(5):
                    vi=injected(v,main,rng)
                    if vi is None:break
                    qi,_=decide(vi,main);out['injected'].append([qi['verdict'],round(float(qi['gain']),3),round(float(qi['any']),3)])
    except ValueError as ex:
        if ex.args and isinstance(ex.args[0],tuple) and ex.args[0][0]=='no profiles':out['verdict']='unmeasured';out['usable']=0
        else:out['verdict']='error';out['error']=repr(ex)[:300]
    (RES/f'{sid}.json').write_text(json.dumps(out,default=float))
    return sid,out['verdict']
def small_mode(q):return {k:float(q[k]) for k in ['gain','se','z','lmin','days','eff']}
def main(workers):
    WIN.mkdir(exist_ok=True);RES.mkdir(exist_ok=True)
    t=orbits();by={sid:[pick(r) for r in g.itertuples(index=False)] for sid,g in t.groupby('source_id',sort=False)}
    n=0
    with ProcessPoolExecutor(workers) as ex:
        pend=[]
        for sid,rows in tables():
            pend.append(ex.submit(one,(sid,rows,by[sid])))
            if len(pend)>=4*workers:
                for f in pend:f.result();n+=1
                pend=[]
        for f in pend:f.result();n+=1
    print(time_now(),'scored',n,'total',len(list(RES.glob('*.json'))),flush=True)
def time_now():return pd.Timestamp.now('UTC').strftime('%H:%M:%S')
if __name__=="__main__":main(int(sys.argv[1]) if len(sys.argv)>1 else 6)
