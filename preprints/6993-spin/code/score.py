"""Test the archived predictions at 2171844 using only relative brightness changes."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from predict import DATA, history

MODELS = ["retro","pro","zero","shiftR","shiftP"]

def read_pairs(path=None):
    f = pd.read_csv(DATA/"predictions.csv", dtype={"site":str},keep_default_na=False)
    if path:
        raw = history(path)
        # Work in centimagnitudes to avoid subtractive rounding in sign tests.
        mag = lambda i: int(round(100*float(raw[i-1][65:70])))
        obs = f[["first","last"]].copy()
        obs["centimag"] = [mag(j)-mag(i) for i,j in zip(f["first"], f["last"])]
        obs.to_csv(DATA/"changes.csv",index=False)
    else:
        obs = pd.read_csv(DATA/"changes.csv")
    f = f.merge(obs,on=["first","last"],validate="one_to_one",how="left")
    if len(f)!=2600 or f.centimag.isna().any():
        raise ValueError("Incomplete pairing")
    f["observed"] = f.centimag/100
    f["zero"] = 0.
    return f

def bydate(f):
    errors = f[MODELS].sub(f.observed,axis=0).abs()
    first = errors.groupby([f.date,f.site,f.band]).mean()
    return first.groupby(level=0).mean()

def summary(e, name):
    block = e.groupby(e.index.str[:7])
    month = block.sum().values
    counts = block.size().values
    k = len(counts)
    samples = np.random.default_rng(69931996).multinomial(k,np.ones(k)/k,size=10000)
    draws = (samples @ month)/(samples @ counts)[:,None]
    avg = e.mean()
    row = dict(sample=name,dates=len(e),months=k,**avg.to_dict())
    for i, key in enumerate(MODELS[1:],1):
        gap = draws[:,i] - draws[:,0]
        row[key+"_gap"] = avg[key] - avg.retro
        row[key+"_lo"], row[key+"_hi"] = np.quantile(gap,[.025,.975])
    alt = avg[["pro","zero"]].idxmin()
    delta = (e[alt]-e.retro).round(10)
    row.update(better_control=alt,wins=int((delta>0).sum()),ties=int((delta==0).sum()),
               losses=int((delta<0).sum()))
    return row

def run(path=None):
    f = read_pairs(path)
    e = bydate(f)
    blocks = {"1996-2008":e[e.index < "2009"],"2009-2025":e[e.index >= "2009"],"all":e}
    result = pd.DataFrame([summary(d,n) for n,d in blocks.items()])
    print(result.round(6).to_string(index=False))
    passed = all((result[m+"_gap"]>0).all() and result.iloc[-1][m+"_lo"]>0 for m in ("zero","pro"))
    print("Both criteria met" if passed else "At least one criterion missed")
    drops = []
    for site in sorted(set(f.site)):
        h = bydate(f[f.site!=site])
        means = h.mean()
        drops.append(dict(site=site,dates=len(h),pro_gap=means.pro-means.retro,
                          zero_gap=means.zero-means.retro))
    omissions = pd.DataFrame(drops)
    print("Site omissions",len(drops),omissions[["pro_gap","zero_gap"]].agg(["min","max"]))
    result.to_csv("era.csv",index=False,float_format="%.10f")
    e.to_csv("dates.csv",float_format="%.10f")
    omissions.to_csv("omit.csv",index=False,float_format="%.10f")
    return result

if __name__=="__main__":
    run(*sys.argv[1:])
