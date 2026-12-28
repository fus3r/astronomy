from rvstest import *
from gefit import hosts
from concurrent.futures import ProcessPoolExecutor
import warnings; warnings.filterwarnings('ignore')
def angles(star,known):
    """Scan angle per transit from the image windows, else from a transit within 0.3 day."""
    th=known.reindex(star.tid).to_numpy();ok=np.isfinite(th)
    if ok.sum()<8:return None
    near=np.array([np.argmin(abs(star.t[ok]-x)) for x in star.t]);close=abs(star.t[ok][near]-star.t)<.3/365.25
    return np.where(ok,th,th[ok][near]),ok|close
def cut(s,m):
    for a in ['tid','t','fov','row','y','ey','sig']:setattr(s,a,getattr(s,a)[m])
    return s
def one(z):
    o,known,(tid,w,f,e)=z;s=Star(tid,w,f,e);a=angles(s,known)
    if a is None:return dict(key=o.key,verdict='no angles')
    th,m=a;s=cut(s,m);return dict(key=o.key,P=o.period,two=o.two,**spectral(s,o,th[m]))
if __name__=="__main__":
    h=hosts();lab=pd.read_csv(D/'cool-validation.csv').set_index('key');img=pd.read_csv(D/'dev-keck.csv').set_index('key')
    m=pd.concat([pd.read_csv(D/f,usecols=['source_id','tid','theta']) for f in ['hosts-measure.csv.gz','cool-measure.csv.gz','recovered-measure.csv.gz']]).groupby(['source_id','tid']).theta.mean()
    jobs=[]
    for sid,v in load(sorted(glob.glob(str(R/'cool-spec-*.zip')))+sorted(glob.glob(str(R/'hot-spec-*.zip')))).items():
        o=h.loc[sid].copy();o['source_id']=sid;jobs.append((o,m.loc[sid],v))
    with ProcessPoolExecutor(6) as ex:d=pd.DataFrame(ex.map(one,jobs)).set_index('key')
    d['sb2']=lab.sb2;d['image']=img.verdict;d['g_im']=img.gain;d['e_im']=img.se;d['vkeck']=lab.vtwo;d.to_csv(D/'rvs-dev.csv')
    c=d[d.index.str.startswith('C')].sort_values(['sb2','e_best']);print(c[['sb2','P','n','vmax','best','e_best','z','rec05','rec50','any','any_lo','any_hi','verdict','image','g_im','e_im','vkeck']].round(2).to_string())
    o=d[~d.index.str.startswith('C')];print(pd.crosstab(o.verdict,o.image));print(o[['P','n','snr','vmax','best','e_best','rec05','any','any_hi','verdict','image','g_im','e_im']].sort_values('e_best').head(28).round(2).to_string());print('cleared H, max gain',o[o.verdict=='cleared'].best.max().round(2),'n',(o.verdict=='cleared').sum())
