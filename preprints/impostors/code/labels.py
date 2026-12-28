"""Write the package tables: labels.csv, keck.csv, null.csv. usage: labels.py OUTDIR"""
from survanalyze import *
from crossmar import cross
def keck():
    # The result column of Table 1 of GEODES III: SB2, Sing., Broad. or not observed.
    import re
    r=re.findall(r'^\s*([CH]\d+)a?\s+(\d{15,19})\s+(.*)$',open(D/'2612.37897.txt').read(),re.M);assert len(r)==77
    lab=lambda c,hot:'double' if 'SB2' in c else 'not observed' if not re.search('Sing|Broad',c) else 'not interpreted' if hot or 'Broad.' in c else 'single'
    # Stars marked "a" rotate fast. The authors do not interpret their spectra.
    fast=set(re.findall(r'^\s*(H\d+)a\s+\d{15,19}',open(D/'2612.37897.txt').read(),re.M))
    q={a:lab(c,a in fast) for a,b,c in r};return q|{a+'a':q[a] for a in fast}
def build(out):
    d=pd.read_csv(D/'survey-table.csv');d=cross(d.drop(columns=[c for c in d if c.startswith('m_')]))
    ok=(d.g_one.isna()|(d.g_one>.4))&(d.g_two.isna()|(d.g_two>.4))&(d.z_extended>3);t=d.verdict.eq('twin');s=d.rv_verdict.eq('twin');c=d.verdict.astype(str).str.startswith('cleared');r=d.rv_verdict.eq('cleared')
    d['evidence']=np.select([(t&r)|(c&s),t&s,s,t&ok,t,c&r,c,r],['conflict','pair, both','pair, spectra','pair, images','pair, provisional','cleared, both','cleared, images','cleared, spectra'],'undecided')
    g=pd.read_csv(D/'gaia-followup.csv').set_index('source_id').status;d['gaia_followup']=d.source_id.map(g)
    from fullscore import orbits
    o=orbits();o=o[o.main].set_index('source_id');d['wobble']=d.source_id.map(o.semi_major_axis/(o.two/2**(1/3)))
    keep=['source_id','key','population','fresh','final','evidence','verdict','gain','se','z','g_one','g_two','z_extended','days','eff','rec05','any','any_lo','any_hi','twin_rms','wide','covered','scr_n','scr_twin','inj_n','inj_clear','inj_twin','rv_verdict','rv_n','rv_days','rv_best','rv_e_best','rv_doppler','rv_e_doppler','rv_rec05','rv_any','rv_any_hi','m_state','m_rho','m_f',
      'phot_g_mean_mag','bp_rp','parallax','period','two','mref','ra','dec','p_dark','m2_dark','strict_sample','gold_sample','comments','known_system','exoplanet_candidate_hrd_proba','gaia_followup','wobble']
    d[keep].sort_values(['population','key']).to_csv(out+'/labels.csv',index=False)
    o=pd.read_csv(D/'cool-outcomes.csv').set_index('key');f=pd.read_csv(D/'cool-final.csv').set_index('key');q=pd.read_csv(D/'dev-keck.csv').set_index('key');v=pd.read_csv(D/'rvs-dev.csv').set_index('key');h=pd.read_csv(D/'keys.csv').merge(pd.read_csv(D/'sources.csv')[['source_id','phot_g_mean_mag','bp_rp']]).set_index('key')
    k=pd.DataFrame(index=q.index);k['source_id']=h.source_id;k['G']=h.phot_g_mean_mag;k['bp_rp']=h.bp_rp;k['period']=q.P;k['two']=q.two;k['keck']=[keck().get(i,'missing') for i in k.index];k['sample']=np.where(k.index.str.startswith('C'),'cool','hot');k['pdark']=o.pdark
    assert all((k.keck[i]=='double')==(str(q.sb2[i])=='True') for i in k.index if i[0]=='C')
    k['blind_score']=f.score;k['blind_gain']=f.gain;k['blind_se']=f.se;k['held_out']=k.index.isin([f'C{i}' for i in range(3,25)])
    for c in ['gain','se','rec05','any','any_lo','any_hi','twin_rms','verdict']:k[c]=q[c]
    for c in ['best','e_best','doppler','e_doppler','verdict']:k['rv_'+c]=v[c]
    k.to_csv(out+'/keck.csv');n=pd.read_csv(D/'null-stars.csv');m=pd.read_csv(D/'null-named.csv')[['star','orbit','named']];n=n.merge(m,on=['star','orbit'],how='left');n['named']=n.named.fillna(False).astype(bool);n.to_csv(out+'/null.csv.gz',index=False)
    if (D/'scrambled-named.csv').exists():pd.read_csv(D/'scrambled-named.csv').to_csv(out+'/scrambled.csv.gz',index=False)
    print(d.evidence.value_counts().to_string());return d,k
if __name__=="__main__":
    d,k=build(sys.argv[1]);print(k.groupby(['sample','keck']).verdict.value_counts().unstack(fill_value=0).to_string());print(k.groupby(['sample','keck']).rv_verdict.value_counts().unstack(fill_value=0).to_string())
