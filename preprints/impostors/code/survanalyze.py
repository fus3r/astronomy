"""The reports fixed in impostors-decisions.md and impostors-spectral-test.md."""
from survtab import table,D
import json,numpy as np,pandas as pd,sys
from scipy.stats import beta
pd.set_option('display.width',240);pd.set_option('display.max_columns',40);pd.set_option('display.max_rows',400)
def wilson(k,n):
    if n==0:return (np.nan,np.nan)
    z=1.96;p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/d;return (round(c-h,3),round(c+h,3))
def auc(s,y):
    a,b=s[y],s[~y];return np.mean([(np.sum(x>b)+.5*np.sum(x==b))/len(b) for x in a]) if len(a) and len(b) else np.nan
def rvs():
    r=[json.loads(f.read_text()) for f in (D/'rvs'/'results').glob('*.json')]
    if not r:return pd.DataFrame(columns=['source_id'])
    q=pd.DataFrame(r);return q[['source_id']+[c for c in ['verdict','best','e_best','z','plus','e_plus','minus','e_minus','doppler','e_doppler','sky','e_sky','sign','n','days','snr','rec05','rec50','any','any_lo','any_hi','vmax','skyrms','xsd'] if c in q]].rename(columns=lambda c:c if c=='source_id' else 'rv_'+c)
def final(r):
    i='twin' if r.verdict=='twin' else 'cleared' if str(r.verdict).startswith('cleared') else ''
    s=r.rv_verdict if r.rv_verdict in ('twin','cleared') else ''
    if i and s:return i if i==s else 'conflict'
    return i or s or ('unmeasured' if r.verdict=='unmeasured' and not isinstance(r.rv_verdict,str) else 'undecided')
def frac(t,g,label):
    rows=[]
    for k,x in t.groupby(g,observed=True):
        n=len(x);a=(x.verdict=='twin').sum();c=x.verdict.astype(str).str.startswith('cleared').sum();rows.append(dict(group=str(k),n=n,twin=a,cleared=c,rest=n-a-c,twin_frac=round(a/n,3),lo=wilson(a,n)[0],hi=wilson(a,n)[1],not_cleared=round(1-c/n,3)))
    print('\n--',label);print(pd.DataFrame(rows).to_string(index=False))
def run():
    d=table();d=d.merge(rvs(),on='source_id',how='left')
    if 'rv_verdict' not in d:d['rv_verdict']=np.nan
    d['final']=[final(r) for r in d.itertuples()];d['cool']=d.bp_rp>1.8;d['fresh']=~d.mirror.astype(bool);d['sb2']=d.comments.isin(['SB2'])
    d['planet']=d.known_system.notna()&~d.sb2;d.to_csv(D/'survey-table.csv',index=False)
    print('scored',len(d),'of 2114. errors',int((d.verdict=='error').sum()))
    print('\n1. image labels by group');print(pd.crosstab([d.fresh,d.population],d.verdict,margins=True).to_string())
    k=d[d.fresh&(d.planet|d.sb2)&d.covered.eq(True)];s=(k.gain/np.maximum(k.se,.1)).to_numpy(float)
    print('\n2. known answers, fresh and covered');print(pd.crosstab(k.sb2.map({True:'SB2',False:'known planet system'}),k.verdict).to_string());print('AUC',round(auc(s,k.sb2.to_numpy()),4),'n',k.sb2.sum(),(~k.sb2).sum())
    print(d[(d.planet|d.sb2)&d.verdict.isin(['twin','other','suspect'])|d.sb2][['key','known_system','comments','fresh','verdict','gain','se','any','rv_verdict','rv_best','rv_e_best','two','period']].round(2).to_string())
    m=d[d.scr_n>0];print('\n3. scrambled orbits: twin',m.scr_twin.sum(),'of',m.scr_n.sum(),round(m.scr_twin.sum()/m.scr_n.sum(),4),'| on stars not labelled twin/other/suspect:',(lambda x:(int(x.scr_twin.sum()),int(x.scr_n.sum()),round(x.scr_twin.sum()/x.scr_n.sum(),4)))(m[~m.verdict.isin(['twin','other','suspect'])]))
    print('4. injected pairs on cleared stars: still cleared',d.inj_clear.sum(),'twin',d.inj_twin.sum(),'of',d.inj_n.sum())
    w=d[d.wide.eq(True)];frac(w,'population','wide subset by group');frac(w,'cool','wide subset by colour (True is red)');dd=w[w.p_dark.notna()]
    frac(dd,pd.cut(dd.p_dark,[-.01,.1,.5,.9,.99,1.]),'wide, by published dark probability');frac(dd,'strict_sample','wide, strict flag');frac(dd,'gold_sample','wide, gold flag')
    a=d[d.population=='D'];frac(a[a.covered.eq(True)],pd.cut(a[a.covered.eq(True)].p_dark,[-.01,.1,.5,.9,.99,1.]),'all covered D, by dark probability');frac(a[a.covered.eq(True)],'gold_sample','all covered D, gold flag')
    t=d[d.verdict=='twin'];ok=(t.g_one.isna()|(t.g_one>.4))&(t.g_two.isna()|(t.g_two>.4))&(t.z_extended>3);print('\n5. image twins',len(t),'pass the naming checks',int(ok.sum()));d['named']=d.key.isin(t[ok].key)
    print('gold twins:');g=t[t.gold_sample.eq(True)];print(g[['key','gain','se','p_dark','m2_dark','period','two','bp_rp','rv_verdict','rv_best','rv_e_best']].round(3).to_string())
    b=d[d.rv_verdict.isin(['twin','cleared','undecided'])];print('\n6. images against spectra');print(pd.crosstab(b.verdict,b.rv_verdict).to_string());both=d[(d.verdict.eq('twin')|d.verdict.astype(str).str.startswith('cleared'))&d.rv_verdict.isin(['twin','cleared'])];print('both decide',len(both),'agree',int((both.final!='conflict').sum()));print(both[both.final=='conflict'][['key','verdict','gain','se','any','rv_verdict','rv_best','rv_e_best','rv_any','comments','known_system','period','two']].round(2).to_string())
    for lab,x in [('image twins',b[b.verdict=='twin']),('image cleared',b[b.verdict.astype(str).str.startswith('cleared')])]:
        for tag,y in [('all',x),('undecided by spectra',x[x.rv_verdict=='undecided'])]:
            if len(y)==0:continue
            wt=1/(y.rv_e_doppler**2+.1**2);print(lab,tag,'n',len(y),'mean Doppler gain',round((wt*y.rv_doppler).sum()/wt.sum(),3),'+-',round(wt.sum()**-.5,3),'median',round(y.rv_doppler.median(),3),'mean image gain',round((wt*y.gain).sum()/wt.sum(),3))
    f=d[d.key.isin(['Gaia-ASOI-00027','Gaia-ASOI-00623','Gaia-ASOI-00839','Gaia-ASOI-00894'])];print(f[['key','verdict','gain','se','g_one','g_two','rv_verdict','rv_doppler','rv_e_doppler','rv_best','rv_e_best']].round(2).to_string())
    if f.rv_doppler.notna().any():x=f[f.rv_doppler.notna()];wt=1/x.rv_e_doppler**2;print('pooled Doppler gain of the four',round((wt*x.rv_doppler).sum()/wt.sum(),2),'+-',round(wt.sum()**-.5,2))
    print('\n7. final labels');print(pd.crosstab(d.population,d.final,margins=True).to_string());d.to_csv(D/'survey-table.csv',index=False)
    return d
if __name__=="__main__":run()
