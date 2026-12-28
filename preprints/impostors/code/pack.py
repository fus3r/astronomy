"""Pack the selected windows and the spectral widths of every scored star, for an offline replay.
usage: pack.py OUTDIR"""
from fullscore import *
from rvsscore import RV,OUT as SPEC,load_one,angles,cut,Star
from concurrent.futures import ProcessPoolExecutor
W=['strip','n','gate'];F=['theta','acmid','center']
def windows(job):
    sid,o=job;o=Orbit(o);p=WIN/f'{sid}.csv.gz'
    if not p.exists():return None
    v=selection(pd.read_csv(p))
    if v.tid.nunique()<10:return None
    return sid,v[['tid','year','pitch','w'+choose(o)]+W+F].rename(columns={'w'+choose(o):'w'})
def spectra(job):
    path,sid=job;z=load_one(path,sid)
    if z is None or not (WIN/f'{sid}.csv.gz').exists():return None
    w=pd.read_csv(WIN/f'{sid}.csv.gz',usecols=['tid','theta']).groupby('tid').theta.mean();s=Star(*z);a=angles(s,w) if len(s.tid) else None
    if a is None or not np.any(a[1]):return None
    th,m=a;s=cut(s,m);use=(z[1]>847.4)&(z[1]<868.6);return sid,z[1][use],s.T,s.tid,s.y,s.ey,s.sig,th[m]
def main(out):
    out=Path(out);t=orbits();m=t[t.main].set_index('source_id',drop=False);done=sorted(int(p.stem) for p in RES.glob('*.json'))
    with ProcessPoolExecutor(5) as ex:q=[x for x in ex.map(windows,[(s,m.loc[s].to_dict()) for s in done],chunksize=8) if x is not None]
    d=pd.concat([x.assign(source_id=s) for s,x in q],ignore_index=True)
    pitch,ip=np.unique(d.pitch.to_numpy(),return_inverse=True);assert len(pitch)<65000
    ids,start=np.unique(d.source_id.to_numpy(),return_index=True);order=np.argsort(start)
    np.savez_compressed(out/'windows.npz',source_id=ids[order],start=np.r_[start[order],len(d)],tid=d.tid.to_numpy(np.int64),year=d.year.to_numpy(float),pitch=pitch,ipitch=ip.astype(np.uint16),
        w=d.w.to_numpy(np.float32),**{k:d[k].to_numpy(np.int16 if d[k].abs().max()>127 else np.int8) for k in W},**{k:d[k].to_numpy(np.float32) for k in F})
    print('windows',len(d),'stars',len(q),round((out/'windows.npz').stat().st_size/1e6,1),'MB')
    jobs=[(f.with_suffix('.zip'),s) for f in sorted(RV.glob('*.json')) for s in json.loads(f.read_text())['sources'] if (SPEC/f'{s}.json').exists() and json.loads((SPEC/f'{s}.json').read_text()).get('verdict') not in ('error','no angles')]
    with ProcessPoolExecutor(5) as ex:r=[x for x in ex.map(spectra,jobs,chunksize=4) if x is not None]
    r=list({x[0]:x for x in r}.values());assert all(np.array_equal(x[1],r[0][1]) for x in r),'wavelength grids differ'
    n=np.cumsum([0]+[len(x[3]) for x in r]);c=lambda i,k:np.concatenate([x[i] for x in r]).astype(k)
    np.savez_compressed(out/'spectra.npz',source_id=np.array([x[0] for x in r]),start=n,wave=r[0][1],mean=np.stack([x[2] for x in r]).astype(np.float32),tid=c(3,np.int64),y=c(4,np.float64),ey=c(5,np.float32),sig=c(6,np.float32),theta=c(7,np.float32))
    print('spectra',len(r),'transits',n[-1],round((out/'spectra.npz').stat().st_size/1e6,1),'MB')
    keep=['source_id','key','population','solution_type','period','period_error','eccentricity','eccentricity_error','t_periastron','t_periastron_error','semi_major_axis','a_thiele_innes','b_thiele_innes','f_thiele_innes','g_thiele_innes','inclination','inclination_error','arg_periastron','arg_periastron_error','pos_ascending_node','pos_ascending_node_error','parallax','two','mref','correlations','phot_g_mean_mag','bp_rp','ra','dec','significance','p_dark','m2_dark','strict_sample','gold_sample','tier','comments','known_system','mirror']
    m[keep].to_csv(out/'orbits.csv.gz',index=False);print('orbits',len(m),round((out/'orbits.csv.gz').stat().st_size/1e6,2),'MB')
if __name__=="__main__":main(sys.argv[1])
