"""Labels against published double-lined binaries (APOGEE, GALAH, Gaia DR3) and visual pairs (WDS). Post hoc, external."""
import sys,numpy as np,pandas as pd
from fullscore import orbits,D
t=orbits();t=t[t.main][['source_id','key','ra','dec','phot_g_mean_mag','bp_rp','population','two','period','p_dark','comments']].reset_index(drop=True)
lab=pd.read_csv(sys.argv[1]).set_index('source_id')[['evidence','verdict','gain','se','rv_verdict','m_state']]
def near(path,rad):
    q=pd.read_csv(path)
    p=q['_1'].astype(str).str.extract(r'^\s*(\d+\.\d+)\s*([+-]\d+\.\d+)').astype(float);o=[]
    for i,(r,d) in enumerate(p.to_numpy()):
        s=np.hypot((t.ra-r)*np.cos(np.radians(d)),t.dec-d);j=int(s.idxmin());assert s[j]*3600<.05,(i,s[j]*3600);o.append(j)
    q['source_id']=t.source_id.to_numpy()[o];return q[q['_r']<=rad]
for n,c in (('kounkel2021',['SBn','Nepoch','qW','Per','K1','_r']),('traven2020',['_r']),('dr3sb2',['Per','K1','K2','_r'])):
    q=near(D/'viz'/f'{n}.csv',2.);m=q.merge(t,on='source_id').join(lab,on='source_id');c=[x for x in c if x in m];print('\n##',n,len(q));print(m[['key']+c+['phot_g_mean_mag','bp_rp','population','two','period','p_dark','comments','evidence','gain','se','rv_verdict','m_state']].to_string(index=False))
q=near(D/'wds.csv',3.);q['s']=pd.to_numeric(q.sep2,errors='coerce');q['dm']=pd.to_numeric(q.mag2,errors='coerce')-pd.to_numeric(q.mag1,errors='coerce');c=q[q.s<1.5].merge(t,on='source_id').join(lab,on='source_id')
print('\n## WDS entries closer than 1.5 arcsec:',len(c),'of',len(q));print(c[['key','WDS','Disc','Comp','Obs1','Obs2','Nobs','s','mag1','mag2','phot_g_mean_mag','population','two','period','p_dark','evidence','gain','se']].sort_values('s').to_string(index=False))
