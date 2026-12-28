"""How many of the image pairs are real? Asked after the labels were final. It changes none of them.

The Doppler part of the spectral gain owes nothing to the images. A single star gives zero on average. A real pair gives
the value expected from its published orbit, lowered by a factor that the stars double at Keck provide.
Reads data/rvs-expected.csv and data/labels.csv, writes data/twin-share.csv. Usage: python3 share.py"""
import os
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
HERE=Path(__file__).resolve().parent;DATA=Path(os.environ.get("IMPOSTORS_DATA",HERE/"data"))
FACTOR=np.linspace(.2,1.4,241);SCATTER=np.linspace(.01,.6,60);REAL=np.linspace(0,1,201);SINGLE=.05
def loglike(x,f,s):return norm.logpdf(x.doppler,f*x.expected,np.sqrt(x.e**2+x.spread**2+s**2))
def main():
    a=pd.read_csv(DATA/"rvs-expected.csv");d=pd.read_csv(DATA/"labels.csv",low_memory=False)
    d["named"]=(d.g_one.isna()|(d.g_one>.4))&(d.g_two.isna()|(d.g_two>.4))&(d.z_extended>3)
    a=a.merge(d[["source_id","named","z","bp_rp","population"]],on="source_id",how="left");a["spread"]=(a.hi-a.lo)/2
    k=a[a["set"]=="keck"];s=a[a["set"]=="survey"].copy();s["named"]=s.named.astype(bool)
    L=np.array([[loglike(k,f,c).sum() for c in SCATTER] for f in FACTOR]);i=np.unravel_index(np.argmax(L),L.shape);W=np.exp(L-L.max());W/=W.sum();m=np.cumsum(W.sum(1))
    print(f"{len(k)} stars double at Keck: factor {FACTOR[i[0]]:.2f} (68% {FACTOR[np.searchsorted(m,.16)]:.2f} to {FACTOR[np.searchsorted(m,.84)]:.2f}), scatter {SCATTER[i[1]]:.2f}");rows=[]
    def share(x,lab):
        P=np.zeros(len(REAL));p0=np.asarray(norm.pdf(x.doppler,0,np.sqrt(x.e**2+SINGLE**2)))
        for u,v in np.argwhere(W>1e-4):P+=W[u,v]*np.exp(np.log(REAL[:,None]*np.exp(np.asarray(loglike(x,FACTOR[u],SCATTER[v])))+(1-REAL[:,None])*p0+1e-300).sum(1))
        c=np.cumsum(P/P.sum());q=[REAL[min(np.searchsorted(c,t),200)] for t in (.025,.16,.5,.84,.975)];w=1/(x.e**2+x.spread**2+.15**2)
        rows.append(dict(group=lab,n=len(x),lo95=q[0],lo68=q[1],mid=q[2],hi68=q[3],hi95=q[4],mean=(w*x.doppler).sum()/w.sum(),se=w.sum()**-.5,pair=(w*FACTOR[i[0]]*x.expected).sum()/w.sum()))
    share(s,"all image pairs");share(s[s.named],"named");share(s[~s.named],"provisional");share(s[s.named&(s.population=="D")],"named, dark table");share(s[s.named&(s.z<5)],"named, signal below 5");share(s[s.named&(s.z>=5)],"named, signal above 5")
    r=pd.DataFrame(rows);r.to_csv(DATA/"twin-share.csv",index=False);print(r.round(2).to_string(index=False))
if __name__=="__main__":main()
