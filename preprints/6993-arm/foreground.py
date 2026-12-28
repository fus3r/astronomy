"""Exact finite witness for exposure-dependent additive quadratic backgrounds.

The signed filter is negative on any quadratic which is nonnegative at six
specified points. This test permits a different quadratic in every exposure.
"""
from pathlib import Path
from fractions import Fraction as F
from math import lcm
import numpy as np
import sys
from check import M, N, WIDTH, check

ROOT=Path(__file__).resolve().parent
Q=10**6  # position units per arcsecond
TOL=10   # independent position allowance per coordinate, in these units
POINTS=((3,6),(1,-6),(3,-2),(7,0),(3,3),(4,6))
# Rows times monomials (1, x, y, x*x, x*y, y*y) give the six cardinal functions.
LAG=((42,-34,41,4,-15,4,96),(42,-20,-3,2,1,0,36),
     (-462,262,-3,-28,-11,4,160),(30,-22,3,4,-1,0,72),
     (126,-46,-1,4,3,-2,30),(-21,10,-3,-1,1,0,9))

def basis():
    # A two-sided inverse for the point evaluations, independent of the data.
    U=[[1,x,y,x*x,x*y,y*y] for x,y in POINTS]
    for i in range(6):
        x,y=POINTS[i]
        check(x*x+y*y<=64,"witness in the 8 arcsec disk")
        for j in range(6):
            check(sum(F(U[k][i]*LAG[k][j],LAG[k][-1]) for k in range(6))==int(i==j),
                  "polynomial reconstruction")
            check(sum(F(LAG[i][k]*U[j][k],LAG[i][-1]) for k in range(6))==int(i==j),
                  "point reconstruction")

def combined(d):
    # Numerator in microarcseconds, denominator M. Interpolation takes the
    # exact first moment of every coadded footprint on the common grid.
    loc=d['sample'].astype(np.int64).cumsum()
    start=np.cumsum(d['span'].astype(np.int64))-d['span']
    c=d['coefficient'].astype(np.int64)
    check(start.size==327745 and int(start[-1]+d['span'][-1])==len(loc) and
          c.shape==loc.shape and np.all(d['span']>0),"stencil size")
    check(c.min()>=0 and np.all(np.add.reduceat(c,start)==M)
          and loc.min()>=0 and loc.max()<WIDTH**2,"stencil normalization")
    return np.stack([np.add.reduceat(c*u,start) for u in
              ((loc%WIDTH-N)*25000,(loc//WIDTH-N)*25000-10000)])

def exposures(d,mean):
    bits=np.unpackbits(d['mask'],axis=0,bitorder='little')
    check(bits.shape==(24,mean.shape[1]) and not bits[18:].any(),"exposure mask")
    delta=d['delta'].astype(np.int64)
    t=d['times'].astype(np.int64)
    check(t.shape==(2,18) and np.all((t>=1)&(t<=3)) and np.all(t.sum(axis=1)==43),
          "exposure time units")
    check(delta.shape==(2,18,2) and abs(delta).max()<Q,"pointing offsets")
    cut=int(d['split'])
    check(0<cut<mean.shape[1],"dither groups")
    for j,s in enumerate((slice(None,cut),slice(cut,None))):
        e=t[j,:,None]*bits[:18,s]
        den=e.sum(axis=0)
        check(den.min()>=9 and den.max()<=43,"coverage")
        # Undo each pixel's exposure-weighted mean displacement, rounded
        # to a microarcsecond. Products are below 5e16 in absolute value.
        base=mean[:,s]*den-M*(delta[j].T@e)
        origin=(base+M*den//2)//(M*den)
        check(np.all(abs(base-origin*M*den)*2<=M*den),"displacement roundoff")
        for i,k in enumerate(e):
            x,y=origin+delta[j,i,:,None]
            check(max(abs(x).max(),abs(y).max())+TOL<=10*Q,"coordinate bound")
            yield j,i,s,k,den,x,y

def moments(w,x,y):
    # Python integers for all weighted products, including the second moments.
    mass=absw=mx=my=mxx=mxy=myy=0
    for a,b,c in zip(w,x.tolist(),y.tolist(),strict=True):
        mass+=a
        absw+=abs(a)
        h=a*b
        k=a*c
        mx+=h
        my+=k
        mxx+=h*b
        mxy+=h*c
        myy+=k*c
    return (mass*Q**2,mx*Q,my*Q,mxx,mxy,myy),absw

def check_frame(b,k,den,x,y,bound):
    # Time-weighted coefficients of the negative signed detector test. The
    # common denominator cancels in the normalized moments.
    l=lcm(*map(int,np.unique(den)))
    div=[0]+[l//j for j in range(1,44)]
    w=[a*div[z] for a,z in zip((-b*k).tolist(),den.tolist(),strict=True)]
    m,a=moments(w,x,y)
    check(m[0]>0,"negative signed area")
    # Either coordinate may change by TOL/Q. Each quadratic monomial
    # changes by at most 20*TOL/Q when both old and new points are in bounds.
    radius=[0,a*TOL*Q,a*TOL*Q,20*a*TOL*Q,20*a*TOL*Q,20*a*TOL*Q]
    weights=[]
    for row in LAG:
        val=sum(p*q for p,q in zip(row[:6],m,strict=True))
        err=sum(abs(p)*q for p,q in zip(row[:6],radius,strict=True))
        weight=F(val-err,row[-1]*m[0])
        check(weight>bound,"positive witness weight with coordinate allowance")
        weights.append(weight)
    return F(m[0],Q*Q*l),min(weights),[float(F(v,m[0])) for v in m]

def run(many=False):
    basis()
    with np.load(ROOT/'data/measurement.npz',allow_pickle=False) as d:
        mean=combined(d)
    with np.load(ROOT/'data/adjusted.npz',allow_pickle=False) as d:
        b=d["many" if many else "refined"][0].astype(np.int64)
    with np.load(ROOT/'data/offset.npz') as d:
        shifts=[d[f"group{j}"].astype(np.int64) for j in range(2)]
    check(b.shape==(327745,) and abs(b).max()<2**31,"detector weights")
    rows=[]
    with np.load(ROOT/'data/exposure.npz',allow_pickle=False) as d:
        for j,i,s,k,den,x,y in exposures(d,mean):
            dx,dy=shifts[j][i]
            check(max(abs(dx).max(),abs(dy).max())<=400,"per-exposure coordinate offset")
            x,y=x+dx,y+dy
            check(max(abs(x).max(),abs(y).max())+TOL<=10*Q,"adjusted coordinates")
            rows.append(check_frame(b[s],k,den,x,y,F(5 if many else 18,1000)))
            print("exposure",j,i,"least share",round(float(rows[-1][1]),7))
    total=sum(v[0] for v in rows)
    check(total==-int(b.sum()) and len(rows)==36,"total and exposure count")
    print("minimum",float(min(r[1] for r in rows)),"total",total,"PASS")
    return np.array([r[2] for r in rows])

if __name__=="__main__":
    run("--many" in sys.argv)
