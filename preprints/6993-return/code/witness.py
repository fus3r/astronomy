"""Separate a repeated dust distribution from the two sets of signed strip sums."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import linprog, nnls
from fractions import Fraction as F

DEN = 10**10
LABELS = [10,17,28,45,70]
COLS = ["whole","half","quarter"]

def read():
    z = np.load("nodes.npz")
    tags = z["tag"]
    assert z["response"].shape==(63,5,4410) and len(tags)==63 and len(z["beta"])==147
    grid = z["response"].reshape(len(tags)*5,-1)
    frame = pd.read_csv("frames.csv").set_index("tag").loc[tags]
    assert (frame.band=="zr").all()
    active = np.repeat(frame.block.eq("active").to_numpy(),5)
    days = np.repeat(frame.night.to_numpy(),5)
    raw = pd.concat([pd.read_csv("flip"+f+"raw.csv.gz",float_precision="round_trip")
                     for f in ("active","previous")])
    raw = raw[(raw.source=="asteroid")&(raw.test=="normal")&raw.tag.isin(tags)]
    index = pd.MultiIndex.from_product([tags,LABELS],names=["tag","lo"])
    def strips(angle):
        a = raw[raw.angle==angle].set_index(["tag","lo"]).reindex(index)
        return a.q.fillna(0.).to_numpy(),a.m.fillna(0.).to_numpy()
    q,m = strips(0)
    assert np.count_nonzero(m)==310 and np.all(grid[m==0]==0)
    for col,val in [(q,"q"),(m,"m")]:
        np.testing.assert_allclose(col.reshape(-1,5).sum(axis=1),frame[val],atol=2e-8,rtol=1e-8)
    return index,grid,active,days,strips

def design(grid,a,m,k):
    # The first block describes a repetition at 1/k strength. The second
    # allows arbitrary additional earlier light from the same model grid.
    h = np.column_stack((grid*np.where(a,1.,1./k)[:,None],grid*(~a)[:,None]))
    b = h[:,np.any(h,axis=0)].T
    b = b/abs(b).sum(axis=1,keepdims=True)
    margin = linprog(-m*a,A_ub=b,b_ub=np.full(len(b),-1e-5),bounds=(-1.,1.))
    if not margin.success:
        raise ArithmeticError(margin.message)
    # Model-only objective. Project zero in 2020/21 and a unit template
    # in 2026 on the repeated cone in nominal noise units.
    root = np.sqrt(np.where(m>0,m,1.))
    x = (b/root).T
    x = x/np.linalg.norm(x,axis=0)
    y = a*np.sqrt(m)
    c,_ = nnls(x,y,maxiter=3000)
    proposed = (y-x@c)/root+.001*margin.x
    proposed[m==0] = 0.
    return np.rint(DEN*proposed).astype(np.int64)

def exact(grid,a,weights):
    # Every binary64 response is a dyadic rational. Clear its denominator
    # column by column. No floating point sign decisions or solver tolerances.
    tests = np.asarray(weights,dtype=np.int64)
    assert tests.ndim==2 and tests.shape[1]==len(a)
    k = [2**j for j in range(len(tests))]
    total = earlier = 0
    values = [[int(v) for v in row] for row in tests]
    for g in grid.T:
        nz = np.flatnonzero(g)
        if not len(nz):
            continue
        total += 1
        earlier += int(np.any(~a[nz]))
        fractions = [(int(i),*float(g[i]).as_integer_ratio()) for i in nz]
        common = max(d for _,_,d in fractions)
        old = [(i,n*(common//d)) for i,n,d in fractions if not a[i]]
        new = [(i,n*(common//d)) for i,n,d in fractions if a[i]]
        for w,factor in zip(values,k,strict=True):
            prev = sum(w[i]*x for i,x in old)
            cur = sum(w[i]*x for i,x in new)
            if prev>0 or prev+factor*cur>0:
                raise ArithmeticError("Positive response to an allowed column")
    return total,earlier

def score(w,q,m):
    v = w.astype(float)/DEN
    scale = np.sqrt((v*v)@m)
    return dict(contrast=v@q,scale=scale,score=(v@q)/scale)

def quality(w,q,m,bound):
    # The exact scalar lower bound appears in the paper. Input q and m
    # are the nearest binary64 numbers to the decimal strip table entries.
    total = sum(int(t)*F(float(x)) for t,x in zip(w,q,strict=True))
    variance = sum(int(t)**2*F(float(x)) for t,x in zip(w,m,strict=True))
    assert total>0 and variance>0 and total**2>F(bound)**2*variance

def run(build=False,per_date=False):
    index,g,a,days,strips = read()
    q,m = strips(0)
    if build:
        data = index.to_frame(index=False)
        for k,name in zip([1,2,4],COLS,strict=True):
            data[name] = design(g,a,m,k)
        data.to_csv("weights.csv",index=False)
    data = pd.read_csv("weights.csv").set_index(["tag","lo"])
    assert data.index.equals(index)
    weights = data[COLS].to_numpy().T
    print("Nonzero columns, additional earlier columns",exact(g,a,weights))
    rows = []
    for name,w,bound in zip(COLS,weights,["8.54","4.72","2.21"],strict=True):
        quality(w,q,m,bound)
        for angle in range(-180,180,10):
            if abs(angle)==10:
                continue
            x,y = strips(angle)
            rows.append(dict(test=name,angle=angle,n=int((y>0).sum()),**score(w,x,y)))
        print(name,score(w,q,m),flush=True)
    pd.DataFrame(rows).to_csv("witness.csv",index=False)
    if per_date:
        table = index.to_frame(index=False)
        for night in np.unique(days):
            use = days!=night
            w = np.zeros(len(m),dtype=np.int64)
            w[use] = design(g[use],a[use],m[use],1)
            table[night] = w
            print("Redesigned omitting",night,flush=True)
        table.to_csv("skipweights.csv.gz",index=False)
    table = pd.read_csv("skipweights.csv.gz").set_index(["tag","lo"])
    assert table.index.equals(index) and list(table.columns)==list(np.unique(days))
    checks = []
    for night in table.columns:
        w = table[night].to_numpy()
        assert np.all(w[days==night]==0)
        exact(g,a,[w])
        checks.append(dict(night=night,**score(w,q,m)))
    pd.DataFrame(checks).to_csv("drop.csv",index=False)
    print("Smallest score omitting a date",min(row["score"] for row in checks))
    print("PASS")

if __name__=="__main__":
    run("--build" in sys.argv,"--per-date" in sys.argv)
