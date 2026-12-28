"""Repeat the free-node calculation with daily release times and two velocity laws."""
from pathlib import Path
import numpy as np
import pandas as pd
from nodes import build

def run():
    data = pd.concat([pd.read_csv("ztf/work"+p+".csv") for p in ("previous","early","reserved")])
    with np.load("nodes.npz") as z:
        tags,base = z["tag"],z["response"]
    sample = data[data.tag.isin(tags)]
    assert list(sample.tag)==list(tags)
    out = np.empty((len(tags),5,2,61,882))
    for j,t in enumerate(sample.itertuples()):
        g,beta,m,q = build(t,range(-30,31),(1.,0.))
        out[j] = g.reshape(5,2,61,882)
        if j%10==0:
            print("Daily grid",j+1,t.night,flush=True)
    np.testing.assert_array_equal(out[:,:,0][:,:,[0,18,30,42,60]].reshape(base.shape),base)
    np.savez_compressed("daily.npz",response=out.reshape(len(tags)*5,-1),tag=tags)
    print("Daily columns",out.size//(5*len(tags)))

if __name__=="__main__":
    run()
