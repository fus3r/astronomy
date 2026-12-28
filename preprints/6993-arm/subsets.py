"""Extremes of the fixed signed contrast under any whole-frame omissions."""
import csv
from math import comb
from pathlib import Path
import numpy as np

DATA = Path(__file__).resolve().parent/"data"

def read():
    values = {}
    with open(DATA/"pixel-groups.csv") as f:
        for r in csv.DictReader(f):
            key = int(r["profiles"]), int(r["pointing"])
            tag, i = int(r["mask"]), int(r["index"])
            values.setdefault(key,{}).setdefault(tag, np.zeros(18))[i] = float(r["weighted_rate"])
    return values

def single(values, dt):
    masks = np.array(list(values))
    rates = np.array(list(values.values())).T
    bits = 1 << np.arange(18)
    eligible = ((bits[:,None] & masks[None,:])!=0).astype(float)
    assert np.all(rates[eligible==0]==0) and eligible.sum(axis=0).min()>=9
    omit = np.arange(1<<18)
    counts = np.bitwise_count(omit)
    signed = np.full(len(omit),np.nan)
    for begin in range(0,len(omit),8192):
        ids = omit[begin:begin+8192]
        keep = (ids[:,None] & bits[None,:])==0
        time = keep*dt
        duration = time @ eligible
        valid = np.all(duration>0,axis=1)
        signed[ids[valid]] = ((time[valid] @ rates)/duration[valid]).sum(axis=1)
    result = {}
    for n in range(18):
        ids = omit[(counts==n)&np.isfinite(signed)]
        if len(ids):
            z = signed[ids]
            result[n] = dict(low=z.min(),high=z.max(),ids=int(ids[z.argmin()]),n=len(z))
    return result,signed[bits]

def run():
    data = read()
    with np.load(DATA/"exposure.npz") as f:
        times = f["times"].astype(float)
    rows = []
    for family in [2,45]:
        (left,a),(right,b) = [single(data[family,i],times[i]) for i in range(2)]
        one = np.r_[a+right[0]["low"],b+left[0]["low"]]
        err = np.loadtxt(DATA/"variance.csv",delimiter=",",skiprows=1)
        print(family,"pixel noise",np.sqrt(err[err[:,0]==family,3].sum()),
              "jackknife",np.sqrt(35)*np.std(one))
        print(family,"profiles, two contributions",left[0]["low"],right[0]["low"])
        for n in range(35):
            options = [(left[i],right[n-i]) for i in left if n-i in right]
            if not options:
                continue
            total = sum(a["n"]*b["n"] for a,b in options)
            x,y = min(options,key=lambda pair: pair[0]["low"]+pair[1]["low"])
            mask = x["ids"] | (y["ids"]<<18)
            names = " ".join(str(i+1) for i in range(36) if mask & (1<<i))
            rows.append(dict(profiles=family,omitted=n,usable=total,possible=comb(36,n),
                             minimum=x["low"]+y["low"],maximum=max(a["high"]+b["high"] for a,b in options),
                             witness=names))
            if n<=8:
                assert total==comb(36,n)
    with open(DATA/"omissions.csv") as f:
        table = list(csv.DictReader(f))
    for entry,old in zip(rows,table,strict=True):
        for key in ("profiles","omitted","usable","possible","witness"):
            assert str(entry[key])==old[key]
        for key in ("minimum","maximum"):
            assert abs(float(old[key])-entry[key])<1e-12
    print("PASS")

if __name__=="__main__":
    run()
