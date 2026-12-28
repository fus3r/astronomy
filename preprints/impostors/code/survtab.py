"""Collect the per-star result files into one table, joined with catalogue columns."""
import json,sys,numpy as np,pandas as pd
from pathlib import Path
D=Path('impostors');RES=D/'full'/'results'
def table():
    rows=[]
    for f in RES.glob('*.json'):
        r=json.loads(f.read_text());m=r.get('main',{});p=r.get('parts',{});x=r.get('modes',{})
        q=dict(source_id=r['source_id'],key=r['key'],population=r['population'],usable=r.get('usable',0),verdict=r['verdict'],error=r.get('error'))
        q.update({k:m.get(k) for k in ['gain','se','z','lmin','days','eff','rec05','rec50','any','any_lo','any_hi','twin_rms','transit_rms','wide','strong','covered','rel','minus','plus','solution_type']})
        for t in ['one','two','early','late']:q['g_'+t]=p.get(t,{}).get('gain');q['e_'+t]=p.get(t,{}).get('se')
        for t in ['simple','extended','angle']:q['g_'+t]=x.get(t,{}).get('gain');q['z_'+t]=x.get(t,{}).get('z')
        s=r.get('scrambled',[]);q['scr_n']=len(s);q['scr_twin']=sum(a[0]=='twin' for a in s);q['scr_clear']=sum(a[0].startswith('cleared') for a in s)
        i=r.get('injected',[]);q['inj_n']=len(i);q['inj_twin']=sum(a[0]=='twin' for a in i);q['inj_clear']=sum(a[0].startswith('cleared') for a in i)
        a=r.get('alternates',[]);q['alt']=';'.join(f"{b['solution_type']}:{b['verdict']}:{b['gain']:.2f}:{b['se']:.2f}" for b in a)
        rows.append(q)
    d=pd.DataFrame(rows)
    c=pd.read_csv(D/'combined.csv',low_memory=False);c=c[~c.duplicated('source_id')]
    keep=['source_id','period','period_error','eccentricity','semi_major_axis','significance','parallax','two','mref','phot_g_mean_mag','bp_rp','ra','dec','p_dark','m2_dark','strict_sample','gold_sample','tier','comments','known_system','gaia_confirmed_id','mirror','exoplanet_candidate_hrd_proba','inclination']
    return d.merge(c[keep],on='source_id',how='left')
if __name__=="__main__":
    d=table();d.to_csv(D/'survey-table.csv',index=False)
    print(len(d),'errors',int((d.verdict=='error').sum()),d.error.dropna().unique()[:3])
    print(pd.crosstab(d.population,d.verdict).to_string())
    print('scrambled twin rate',d.scr_twin.sum(),'/',d.scr_n.sum(),' injected: called cleared',d.inj_clear.sum(),'twin',d.inj_twin.sum(),'of',d.inj_n.sum())
