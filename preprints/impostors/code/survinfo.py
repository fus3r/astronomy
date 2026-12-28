"""Independent Gaia quantities for the survey and Keck stars: spectra, velocity scatter, atmosphere."""
from gecat import *
s=pd.read_csv(base/'survey-list.csv').source_id.tolist()+pd.read_csv(base/'keys.csv').source_id.tolist()
c=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY="SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.gaia_source'"),timeout=120).text.split()[1:]
c=[x.strip('"') for x in c]
want=[x for x in c if any(k in x for k in ['radial_velocity','rv_','vbroad','grvs','rvs_','gspphot','non_single','gspspec','logg','teff','mh_','ag_','phot_bp_rp_excess','astrometric_excess','ipd_'])]
(base/'source-columns.txt').write_text('\n'.join(c));print(len(c),want,flush=True)
drop=('_lower','_upper','_upp','_low');want=[w for w in want if not w.endswith(drop)][:70]
q=query('survey-info',"SELECT source_id,phot_g_mean_mag,bp_rp,parallax,ruwe,"+','.join(want)+" FROM gaiadr4.gaia_source WHERE source_id IN ("+','.join(map(str,s))+")")
print(q.notna().mean().round(2).to_dict())
