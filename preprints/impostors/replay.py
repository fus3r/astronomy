"""Recompute the labels from the extracted measurements. Works offline.

    python3 replay.py images     width test of every star from data/windows.npz
    python3 replay.py checks     scrambled orbits and injected pairs (slower)
    python3 replay.py spectra    line-width test from data/spectra.npz

Each stage compares its results with data/labels.csv and ends in "Replay passed" or fails.
"""
import argparse,os,sys,time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):os.environ.setdefault(k,"1")
HERE=Path(__file__).resolve().parent;DATA=Path(os.environ.get("IMPOSTORS_DATA",HERE/"data"))
sys.path.insert(0,str(HERE/"code"));sys.dont_write_bytecode=True
import numpy as np,pandas as pd,warnings
warnings.filterwarnings("ignore")
from fullscore import geometry,scrambled,injected,analyze,decide,choose,Orbit
import rvstest as spec
_={}
def load():
    if not _:
        _["w"]=dict(np.load(DATA/"windows.npz"));_["s"]=dict(np.load(DATA/"spectra.npz"))
        _["o"]=pd.read_csv(DATA/"orbits.csv.gz").set_index("source_id",drop=False)
        _["at"]={int(s):i for i,s in enumerate(_["w"]["source_id"])};_["as"]={int(s):i for i,s in enumerate(_["s"]["source_id"])}
    return _
def orbit(sid):return Orbit(load()["o"].loc[sid].to_dict())
def windows(sid):
    d=load()["w"];i=load()["at"][sid];k=slice(d["start"][i],d["start"][i+1]);tid=d["tid"][k]
    v=pd.DataFrame(dict(tid=tid,year=d["year"][k],row=(tid>>12)&7,fov=1+((tid>>15)&3),ac=tid&4095,pitch=d["pitch"][d["ipitch"][k]]))
    for c in ("strip","n","gate"):v[c]=d[c][k].astype(int)
    for c in ("theta","acmid","center"):v[c]=d[c][k].astype(float)
    v["w"+choose(orbit(sid))]=d["w"][k].astype(float);return v
def image(sid):
    o=orbit(sid);v=geometry(windows(sid),o);q,_c=decide(v,o)
    r=dict(source_id=sid,verdict=q["verdict"],gain=q["gain"],se=q["se"],z_extended=analyze(v,o,"extended")[0]["z"])
    for tag,f in (("one",1),("two",2)):
        x=v[v.fov==f];r["g_"+tag]=analyze(x,o)[0]["gain"] if x.tid.nunique()>=10 else np.nan
    return r
def check(sid):
    o=orbit(sid);v0=windows(sid);v=geometry(v0,o);q,_c=decide(v,o);rng=np.random.default_rng([2712,sid%(2**31)]);s=[];j=[]
    for k in range(10):
        m=scrambled(o,rng);s.append(decide(geometry(v0,m),m)[0]["verdict"])
    if q["verdict"] in ("cleared","cleared+"):
        for k in range(5):
            x=injected(v,o,rng)
            if x is None:break
            j.append(decide(x,o)[0]["verdict"])
    return dict(source_id=sid,scr_n=len(s),scr_twin=s.count("twin"),inj_n=len(j),inj_clear=sum(a.startswith("cleared") for a in j),inj_twin=j.count("twin"))
class Saved(spec.Star):
    """A star rebuilt from its mean spectrum and the line widths of its transits."""
    def __init__(self,i):
        d=load()["s"];k=slice(d["start"][i],d["start"][i+1]);self.x=np.log(d["wave"])*spec.C;self.px=np.median(np.diff(self.x));self.T=d["mean"][i].astype(float)
        self.tid=d["tid"][k];self.t=spec.times(self.tid);self.fov=(self.tid>>15)&3;self.row=(self.tid>>12)&7
        self.y,self.ey,self.sig=d["y"][k],d["ey"][k].astype(float),d["sig"][k].astype(float);self.theta=d["theta"][k].astype(float)
        s=spec.smooth(self.T);d1=np.gradient(s,self.px);d2=np.gradient(d1,self.px);z=np.linspace(-1,1,len(s))
        self.B=np.column_stack([s,s*z,s*z*z,np.ones_like(s),d1,d2]);self.inner=slice(8,-8);self.P=np.linalg.pinv(self.B[self.inner])
def line(sid):
    s=Saved(load()["as"][sid]);q=spec.spectral(s,orbit(sid),s.theta);return dict(source_id=sid,rv_verdict=q["verdict"],rv_best=q["best"],rv_e_best=q["e_best"],rv_doppler=q["doppler"],rv_e_doppler=q["e_doppler"])
def compare(d,columns,exact,tol):
    ref=pd.read_csv(DATA/"labels.csv").set_index("source_id");d=d.set_index("source_id");r=ref.loc[d.index]
    for c in exact:
        bad=d.index[(d[c].astype(str)!=r[c].astype(str)).to_numpy()];assert len(bad)==0,(c,len(bad),[(int(b),d.at[b,c],r.at[b,c]) for b in bad[:5]])
    for c in columns:
        a,b=d[c].to_numpy(float),r[c].to_numpy(float);assert np.array_equal(np.isnan(a),np.isnan(b)),c;e=np.nanmax(abs(a-b)/(1+abs(b)));assert e<tol,(c,e)
        print(f"  {c}: largest difference {e:.1e}")
def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage",choices=["images","checks","spectra"]);p.add_argument("--workers",type=int,default=max(1,(os.cpu_count() or 2)//2))
    p.add_argument("--every",type=int,default=1,help="use one star in this many, for a quick look");a=p.parse_args();t=time.time()
    ids=list(load()["as" if a.stage=="spectra" else "at"])[::a.every];f=dict(images=image,checks=check,spectra=line)[a.stage]
    with ProcessPoolExecutor(a.workers) as ex:d=pd.DataFrame(ex.map(f,ids,chunksize=8))
    if a.stage=="images":print(d.verdict.value_counts().to_string());compare(d,["gain","se","g_one","g_two","z_extended"],["verdict"],2e-3)
    if a.stage=="checks":print(d.drop(columns="source_id").sum().to_string());compare(d,[],["scr_n","scr_twin","inj_n","inj_clear","inj_twin"],0)
    if a.stage=="spectra":print(d.rv_verdict.value_counts().to_string());compare(d,["rv_best","rv_e_best","rv_doppler","rv_e_doppler"],["rv_verdict"],5e-3)
    print("Replay passed",a.stage,len(d),"stars",round(time.time()-t),"s")
if __name__=="__main__":main()
