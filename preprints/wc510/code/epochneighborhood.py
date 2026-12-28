"""Supplementary spatial controls. Keep the occulted star and the original field fixed."""
from epochget import *
from astropy.coordinates import SkyCoord
from astropy import units as u
from contextlib import contextmanager
import os,shutil
fields=['east','west','north','south']
@contextmanager
def field(k):
    current=Path.cwd()
    p=Path('epochs')/k
    (p/'epoch').mkdir(exist_ok=True,parents=True)
    if not (p/'epoch'/'gaia.csv').exists():shutil.copyfile(D/'gaia.csv',p/'epoch'/'gaia.csv')
    os.chdir(p)
    try:yield
    finally:os.chdir(current)
def matched(k):
    p=SkyCoord(RA*u.deg,DEC*u.deg)
    label=dict(east=90,west=270,north=0,south=180)[k]
    target=p.directional_offset_by(label*u.deg,1.12*u.deg)
    ra,dec=target.ra.deg,target.dec.deg
    phot="source_id,ra,dec,phot_g_mean_mag,bp_rp,nu_eff_used_in_astrometry,ruwe,astrometric_params,astrometric_matched_transits,blended,unreliable_astrometry,unreliable_g_photometry,phot_g_mean_flux_over_error"
    adql=f"SELECT {phot} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.5)) AND phot_g_mean_mag BETWEEN 14.5 AND 16.1"
    t=tap("field",adql)
    a=pd.read_csv(D/'gaia.csv').iloc[0]
    b=t[(abs(t.phot_g_mean_mag-a.phot_g_mean_mag)<.45)&(abs(t.bp_rp-a.bp_rp)<=.20)&(t.ruwe<1.2)&(t.blended==0)].copy()
    b['sep_deg']=target.separation(SkyCoord(b.ra.to_numpy()*u.deg,b.dec.to_numpy()*u.deg)).deg
    b=b.sort_values('sep_deg').reset_index(drop=True).head(218)
    b['group']=np.arange(len(b))//6
    b.to_csv(D/'matched.csv',index=False)
    print(k,'field',len(t),'selected',len(b),round(ra,5),round(dec,5),flush=True)
    return b
def get(k):
    for j,w in matched(k).groupby('group'):
        try:
            z=fetch(f'stars{j:02}',w.source_id.tolist())
        except requests.HTTPError as e:
            if e.response.status_code in (403,429):raise
            print('miss',k,j,str(e)[:80],flush=True);time.sleep(30);continue
        except (requests.RequestException,ValueError) as e:
            print('miss',k,j,str(e)[:80],flush=True);time.sleep(30);continue
        with ZipFile(z) as ar:
            s={int(name.split('_')[-1].split('.')[0]) for name in ar.namelist() if name.endswith('.fits')}
            assert s<=set(w.source_id)
        if len(s)<len(w):print('incomplete',k,j,len(s),len(w),flush=True)
        time.sleep(2.)
if __name__=="__main__":
    sel=[k for k in sys.argv[1:] if k in fields] or fields
    if 'tables' in sys.argv:
        used=set(pd.read_csv(D/'matched.csv').source_id)
        for k in sel:
            with field(k):
                b=matched(k)
                assert not (used&set(b.source_id))
                used.update(b.source_id)
    if 'images' in sys.argv:
        for k in sel:
            with field(k):get(k)
