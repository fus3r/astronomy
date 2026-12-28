"""Remove a freely chosen linear trend for each site, filter and date.

Keep only triples whose three edges are all in the public prediction table.
The closure check also protects against an incorrect ordering of the reports.
"""
import numpy as np
import pandas as pd
from score import read_pairs, bydate, summary, MODELS

def residuals(f):
    output = []
    for (date,site,band),g in f.groupby(["date","site","band"]):
        edges = {(r.first,r.last):r for r in g.itertuples()}
        for (i,k),end in edges.items():
            for (p,j),mid in edges.items():
                if p!=i or (j,k) not in edges:
                    continue
                last = edges[j,k]
                if mid.centimag+last.centimag!=end.centimag:
                    raise ValueError("Magnitude differences do not close.")
                w = mid.hours/end.hours
                values = {m:getattr(mid,m)-w*getattr(end,m) for m in [*MODELS,"observed"]}
                output.append(dict(date=date,site=site,band=band,**values))
    return pd.DataFrame(output)

if __name__=="__main__":
    f = read_pairs()
    print("Pair mean",f.observed.mean())
    t = residuals(f)
    print("Triples",len(t))
    subsets = {"triples":t,"short":f[f.hours<1],"long":f[f.hours>=1],
               "small":f[f.observed.abs()<=.6],"rounding":f[f.observed.abs()>=.1]}
    table = []
    for key,sample in subsets.items():
        tab = summary(bydate(sample),key)
        table.append(dict(n=len(sample),**tab))
    result = pd.DataFrame(table)
    print(result.iloc[:,:14].round(5).to_string(index=False))
    result.to_csv("sensitivity.csv",index=False,float_format="%.10f")
