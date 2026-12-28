"""Brightness of labelled stars against single dwarfs of the same colour. Post hoc check, changes no label.
A pair of equal stars is 0.753 mag brighter than one of them. The reference is the median of Gaia candidates
labelled cleared or with a known planetary system, in a sliding colour window."""
from survtab import table,D
import numpy as np,pandas as pd
def excess(t):
    t=t.copy();t['MG']=t.phot_g_mean_mag+5*np.log10(t.parallax/100.)
    ref=t[(t.verdict.astype(str).str.startswith('cleared'))|(t.known_system.notna()&t.comments.ne('SB2'))];x=ref.bp_rp.to_numpy();y=ref.MG.to_numpy()
    def at(c,me):
        d=abs(x-c);d=np.where(ref.source_id.to_numpy()==me,9.,d);k=np.argsort(d)[:21];k=k[d[k]<.35]
        if len(k)<8:return np.nan
        p=np.polyfit(x[k]-c,y[k],1);r=y[k]-np.polyval(p,x[k]-c);p=np.polyfit((x[k]-c)[abs(r)<2.5*1.4826*np.median(abs(r))+.05],y[k][abs(r)<2.5*1.4826*np.median(abs(r))+.05],1);return p[1]
    t['excess']=[at(c,s)-m for c,s,m in zip(t.bp_rp,t.source_id,t.MG)];return t
if __name__=="__main__":
    t=excess(table());t['known']=np.where(t.comments.eq('SB2'),'SB2',np.where(t.known_system.notna(),'planet system',''))
    rng=np.random.default_rng(1);f=lambda x:pd.Series(dict(n=len(x),median=x.median(),lo=np.quantile([np.median(rng.choice(x,len(x))) for _ in range(2000)],.025),hi=np.quantile([np.median(rng.choice(x,len(x))) for _ in range(2000)],.975),above_0p4=(x>.4).mean()))
    for lab,g in [('all',t),('red, BP-RP>1.8',t[t.bp_rp>1.8]),('bluer',t[t.bp_rp<=1.8])]:
        g=g[g.excess.notna()];print('\n',lab);print(g.groupby('verdict').excess.apply(f).unstack().round(2).to_string())
    print(t[t.known!=''].groupby('known').excess.apply(lambda x:f(x.dropna())).unstack().round(2).to_string())
