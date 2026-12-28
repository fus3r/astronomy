"""The planned injection and 270-template tests. Run in the replay directory."""
import numpy as np
import pandas as pd
from fliptest import summarize
from camera import REFERENCE

KEY = ["shift","width","power","cutoff","profile"]

def recover(frames):
    x = pd.read_csv("injections.csv.gz").merge(frames[["tag","night","block"]],on="tag")
    data = []
    for (shift,frac),sample in x.groupby(["shift","fraction"]):
        z = summarize(sample)
        if frac==0:
            baseline = z["scale"]
        change = z["scale"]-baseline
        data.append(dict(shift=shift,fraction=frac,added=frac*REFERENCE,change=change,**z))
    out = pd.DataFrame(data)
    out.to_csv("recovery.csv",index=False)
    print("On-track recovered changes")
    print(out.pivot(index="shift",columns="fraction",values="change").round(5))

def ratio(prev,ref,scale):
    # Largest equal, adverse additive error that leaves a contradiction.
    return (scale*ref-prev)/(1.+scale)

def compare(frames):
    c = pd.read_csv("response.csv.gz")
    t = pd.concat([pd.read_csv("flip"+f+"raw.csv.gz") for f in ("active","previous")])
    t = t[(t.test=="normal") & (t.source=="asteroid") & (abs(t.angle)>=20)]
    active = frames.loc[frames.block=="active","nu"]
    select = frames.nu.between(active.min(),active.max()) & frames.band.eq("zr")
    cells,rotations,leave,columns = [],[],[],[]
    for name,d in [("r",frames[select]),("all",frames)]:
        current = d.block=="active"
        sub = d[["tag","night","m","q"]].assign(epoch=np.where(current,"active","earlier"))
        g = c.merge(sub[["tag","epoch","night"]],on="tag")
        table = g.pivot_table(index=KEY,columns="epoch",values="response",aggfunc="sum")
        base = sub.groupby("epoch")[["q","m"]].sum()
        a = base.q/base.m
        table = table/base.m
        assert len(table)==270 and table.min().min()>0
        table["ratio"] = table.earlier/table.active
        columns.append(table.reset_index().assign(sample=name))
        for shift in ["all",-30,-12,0,12,30]:
            grid = table if shift=="all" else table.loc[shift]
            floor = grid.ratio.min()
            cells.append(dict(sample=name,shift=shift,earlier=a.earlier,active=a.active,
                              min_ratio=floor,max_ratio=grid.ratio.max(),
                              epsilon=ratio(a.earlier,a.active,floor)))
        floor = table.ratio.min()
        for night in sub.night.unique():
            f = sub[sub.night!=night].groupby("epoch")[["q","m"]].sum()
            v = g[g.night!=night].pivot_table(index=KEY,columns="epoch",values="response",
                                               aggfunc="sum")/f.m
            val = f.q/f.m
            assert v.min().min()>0
            k = (v.earlier/v.active).min()
            leave.append(dict(sample=name,night=night,earlier=val.earlier,active=val.active,
                              min_ratio=k,epsilon=ratio(val.earlier,val.active,k)))
        control = t.merge(sub[["tag","epoch"]],on="tag")
        for angle,q in control.groupby("angle"):
            f = q.groupby("epoch")[["q","m"]].sum()
            val = f.q/f.m
            rotations.append(dict(sample=name,angle=angle,earlier=val.earlier,active=val.active,
                                  epsilon=ratio(val.earlier,val.active,floor)))
        print(name,"full amplitudes",a.to_dict(),"nominal scales",(1/np.sqrt(base.m)).to_dict())
    pd.concat(columns).to_csv("models.csv",index=False)
    for file,rows in [("mixture",cells),("leave",leave),("offaxis",rotations)]:
        d = pd.DataFrame(rows)
        print(file,d.groupby("sample").epsilon.agg(["min","max"]))
        d.to_csv(file+".csv",index=False)

if __name__=="__main__":
    frames = pd.read_csv("frames.csv")
    recover(frames)
    compare(frames)
