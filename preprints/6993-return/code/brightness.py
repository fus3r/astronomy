"""Daily grid. Construct the contrasts without observed q, then bound their leakage."""
from fractions import Fraction as F
import sys
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from witness import read, DEN, score, quality
from scipy.sparse import hstack,vstack,csr_matrix,diags
def designupper(h,a,m,k,flux):
    step=np.log(24000.)/146
    mass=np.full(h.shape[1],step)
    mass[np.isin(np.arange(len(mass))%147,[0,146])]*=.5
    root=np.sqrt(np.where(m>0,m,1.))
    g=csr_matrix(h)
    old=diags((~a)/root)@g
    act=diags(a/root)@g
    n=g.shape[1]
    pool=hstack((act+old/k,old),format='csr')
    blocks=vstack([pool,csr_matrix(np.r_[mass/k,mass][None,:]/flux)],format='csr')
    norms=np.sqrt(np.asarray(blocks.power(2).sum(axis=0)).ravel())
    blocks=(blocks@diags(1/norms)).tocsc()
    y=np.r_[a*np.sqrt(m),0.]
    use=np.zeros(blocks.shape[1],bool)
    use[:n]=(np.arange(n)//882)==30
    for it in range(60):
        x=blocks[:,use].toarray()
        c,res=nnls(x,y,maxiter=3000)
        e=y-x@c
        scores=blocks.T@e

        if scores.max()<1.e-7:
            break
        use[use]=c>1.e-10
        use[np.argsort(-scores)[:min(384,(scores>1.e-7).sum())]]=True
    w=np.rint(DEN*e[:-1]/root).astype(np.int64)
    un=(pool.T@(w/DEN*root))/np.r_[mass/k,mass]
    return w,un.max()

def ceiling(h,a,weights,factors):
    # Test each dyadic column exactly against the rounded score coefficients.
    # B is defined using a step of 0.06908 and half weight on both end nodes.
    op = csr_matrix(h.T)
    vals = [[int(v) for v in row] for row in weights]
    maximum = [F(0) for _ in vals]
    for j in np.flatnonzero(np.diff(op.indptr)):
        sl = slice(op.indptr[j],op.indptr[j+1])
        numer = [(int(i),*float(x).as_integer_ratio())
                 for i,x in zip(op.indices[sl],op.data[sl],strict=True)]
        den = max(d for _,_,d in numer)
        old = [(i,n*(den//d)) for i,n,d in numer if not a[i]]
        new = [(i,n*(den//d)) for i,n,d in numer if a[i]]
        step = 3454 if j%147 in (0,146) else 6908
        for t,(w,k) in enumerate(zip(vals,factors,strict=True)):
            p = sum(w[i]*x for i,x in old)
            v = max(p,p+k*sum(w[i]*x for i,x in new))
            if v>0 and v*100000*maximum[t].denominator>maximum[t].numerator*den*step:
                maximum[t] = F(v*100000,den*step)
    return maximum

def smooth(h,a,m):
    from itertools import product
    beta = np.load("nodes.npz")["beta"]
    profiles = np.array([.25*(beta/.006)**s/(1+(beta/c)**5)
                         for s,c in product([-.2,.3,.8],[.04,.075,.15])])
    values = h.reshape(len(a),2,61,3,2,147)
    old = values[~a].sum(axis=0)@profiles.T/m[~a].sum()
    new = values[a].sum(axis=0)@profiles.T/m[a].sum()
    assert min(old.min(),new.min())>0
    table = []
    for j,normal in enumerate([1,0]):
        for t in range(61):
            ratios = old[j,t]/new[j,t]
            table.append(dict(normal=normal,shift=t-30,minimum=ratios.min(),maximum=ratios.max()))
    pd.DataFrame(table).to_csv("daily-smooth.csv",index=False)

def calculate():
    index,_,a,days,strips = read()
    q,m = strips(0)
    with np.load("daily.npz") as z:
        h = z["response"]
        np.testing.assert_array_equal(z["tag"],
                                      index.get_level_values(0).to_numpy()[::5])
    assert h.shape==(len(a),107604)
    if "--build" in sys.argv:
        table = index.to_frame(index=False)
        for k,key in [(1,"whole"),(2,"half")]:
            table[key] = designupper(h,a,m,k,100)[0]
        table.to_csv("daily-weights.csv",index=False)
    if "--per-date" in sys.argv:
        table = index.to_frame(index=False)
        for night in np.unique(days):
            use = days!=night
            w = np.zeros(len(a),dtype=np.int64)
            w[use] = designupper(h[use],a[use],m[use],1,100)[0]
            print(night,score(w,q,m),flush=True)
            table[night] = w
        table.to_csv("daily-skip.csv.gz",index=False)
    smooth(h,a,m)
    table = pd.read_csv("daily-weights.csv").set_index(["tag","lo"])
    assert table.index.equals(index)
    weights = table[["whole","half"]].to_numpy().T
    limits = ceiling(h,a,weights,[1,2])
    s = []
    for key,w,floor,upper,peak in zip(["whole","half"],weights,["7.727","4.385"],
                                       [".00116",".00100"],limits,strict=True):
        quality(w,q,m,floor)
        variance = sum(int(t)**2*F(float(x)) for t,x in zip(w,m,strict=True))
        assert peak**2<F(upper)**2*variance
        value = float(peak)/np.sqrt(float(variance))
        print(key,"per brightness",value,score(w,q,m),flush=True)
        for angle in range(-180,180,10):
            if abs(angle)==10:
                continue
            x,y = strips(angle)
            s.append(dict(test=key,angle=angle,penalty=value,n=int((y>0).sum()),**score(w,x,y)))
    pd.DataFrame(s).to_csv("daily-scores.csv",index=False)
    table = pd.read_csv("daily-skip.csv.gz").set_index(["tag","lo"])
    assert table.index.equals(index) and list(table.columns)==list(np.unique(days))
    # No inference from solver convergence. Test the released weights again.
    penalties = ceiling(h,a,table.to_numpy().T,[1]*len(table.columns))
    out = []
    for night,peak in zip(table.columns,penalties,strict=True):
        w = table[night].to_numpy()
        assert np.all(w[days==night]==0)
        v = score(w,q,m)
        out.append(dict(night=night,penalty=float(peak)/DEN/v["scale"],**v))
    out = pd.DataFrame(out)
    out.to_csv("daily-drop.csv",index=False)
    print("Omission score, largest penalty, minimum net at B=100",
          out.score.min(),out.penalty.max(),(out.score-100*out.penalty).min())
    print("PASS")

if __name__=="__main__":
    calculate()
