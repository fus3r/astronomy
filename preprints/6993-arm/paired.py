"""Verify the paired detector calculation using only the two archives and row tables.

The response arithmetic is exact on the distributed grids. The continuous geometry
of the rows and the orbit enclosures are separate floating-point checks.
"""
from csv import DictReader
from fractions import Fraction as F
from math import floor,ceil
from pathlib import Path
import numpy as np
from check import (N,K,W,M,P,Y,WIDTH,check,convolution,drift,linear,footprint)

ROOT=Path(__file__).resolve().parent
Q=10**7
Z=8*Q

def interpolate(values):
    # Uniform knot distance = 200 mas = 8 grid steps. Denominator becomes Z.
    a=np.asarray(values,dtype=np.int64)
    check(a.shape==(43,) and np.all(abs(a)<=2*Q) and a[0]==a[-1]==0,
          "horizontal knots")
    line=np.zeros(WIDTH,dtype=np.int64)
    for j in range(8):
        line[N+40+j:N+376+j:8]=(8-j)*a[:-1]+j*a[1:]
    return line

def reference(directory=ROOT/"paired", slabs=8):
    plus=np.zeros((WIDTH,WIDTH),dtype=np.int64)
    goal=np.zeros_like(plus)
    with (directory/"fine.csv").open() as f:
        rows=list(DictReader(f))
    err={(int(r["row"]),int(r["index"])):F(r["bound"]) for r in rows}
    check(len(err)==len(rows),"unique interval bounds")
    inputs=(directory/"input.txt").read_text().splitlines()
    check(slabs in (8,24) and len(inputs)==slabs,"row count")
    length=24//slabs
    for j,record in enumerate(inputs):
        row,k,m,a,b,*w=map(F,record.split())
        allowed=F(1,10**14)
        check(row==j and len(w)==129 and min(w)>=0 and
              abs(k-F(113,100))<allowed and abs(m-F(112,100))<allowed
              and abs(a-F(-360+25*length*j,1000))<allowed
              and abs(b-F(-360+25*length*(j+1),1000))<allowed,"row definition")
        f,g,h=w[:43],w[43:86],w[86:]
        check(g[1]==h[1]==0, "inactive interval")
        loss=[F(0)]*43
        for i in range(42):
            if f[i] or f[i+1]:
                d=err.pop((j,i))
                check(F(0)<=d<F(1,10),"gap bound")
                for t in (i,i+1):
                    loss[t]=max(loss[t],d+F(2,100000))
        c=interpolate([ceil(x*Q) for x in f])
        z=interpolate([floor((x-d)*Q) for x,d in zip(f,loss,strict=True)])
        gp=interpolate([ceil(x*Q) for x in g])
        hp=interpolate([ceil(x*Q) for x in h])
        for r in range(-14+length*j,-14+length*(j+1)):
            plus[N+r]=c
            goal[N+r]=z
            goal[N+46-r-1]=-gp
            goal[N-44-r-1]=-hp
    check(not err,"all gap bounds used")
    check(plus.max()<=Z+8 and np.all(np.abs(goal)<=Z+8) and np.all(plus>=goal),
          "signed pattern")
    # Include every vertex belonging to a cell touching the closed 9.20 arcsec disk.
    t=np.arange(-N,N+1)*25
    x,y=np.meshgrid(t,t-10)
    reach=(np.maximum(abs(x)-25,0)**2+np.maximum(abs(y)-25,0)**2<=9200**2)
    return plus,goal,reach

def smooth(a,blur):
    # Horizontal offsets are atoms on knots. Vertical offsets are uniform in cells.
    y,x=np.nonzero(a)
    out=np.zeros_like(a)
    check(x.min()>=8 and x.max()<WIDTH-8 and y.min()>=7 and y.max()<WIDTH-8,
          "kernel support")
    # All products and partial sums have magnitude <= (Z+8)*(104*P//100) < 2^63.
    for j,i in np.ndindex(blur.shape):
        out[y+j-7,x+i-8]+=a[y,x]*int(blur[j,i])
    # Round down for all three upper inequalities, including the negative one.
    return np.floor_divide(out,Z)

def run():
    with np.load(ROOT/"data/measurement.npz",allow_pickle=False) as m, \
         np.load(ROOT/"data/paired.npz",allow_pickle=False) as d:
        data={j:m[j] for j in ("flux","span","coefficient","sample")}
        data["weights"]=d["weights"]
        grids,weights,image=footprint(data)
        optics=m["optics"].astype(np.int64)
        blur=d["blur"].astype(np.int64)
    check(optics.shape==(2,2*K+1,2*K+1) and optics.min()>=0 and
          np.all(optics.sum(axis=(1,2))==P),"point responses")
    check(blur.shape==(16,17) and blur.min()>=0 and blur.sum()==P and
          np.array_equal(blur,blur[::-1]) and np.array_equal(blur,blur[:,::-1]),
          "compact kernel")
    plus,goal,reach=reference()
    count=int(plus.sum())
    check(count>0,"normalization")
    signed=smooth(goal,blur)
    targets=[signed,smooth(-plus,blur),signed]
    inside=np.pad(reach,K)
    for n,(a,g) in enumerate(zip(grids,targets,strict=True)):
        check(np.count_nonzero(g[~reach])==0 and np.abs(g).max()<=P+1000,"support")
        rt=np.pad(g*W,K)
        for label,p in zip(["all","solar"],optics,strict=True):
            response=convolution(a,p)
            if n==2:
                drift(response[K:K+WIDTH,K:K+WIDTH],g,reach)
            excess=response-rt
            high=int(excess[inside].max())
            ext=excess[~inside]
            peak=int(ext.max())
            mass=sum(map(int,ext[ext>0]))
            print(["comparison","negative upper","one mas"][n],label,
                  "maximum interior residual",high,"exterior peak",peak,
                  "exterior positive sum",mass,flush=True)
            check(high<=0,"optical inequality")
            if n==1: check(peak<=0,"outside upper")
    terms=[linear(w,image) for w in weights]
    print("scaled central area",count,"integer flux products and detector weight sums",terms)
    for sky in (0,42000,73370,100000,103272,117140,150000,170000,192307):
        d,u,r=(F((v-sky*a)*Z,W*Y*count) for v,a in terms)
        check(u<0,"positive denominator")
        print("sky",sky,"signed",float(d),"upper",float(-u),"drift",float(r),
              "drift ratio",float(-r/u))
        if sky in (0,100000):
            top=2993904609970739 if sky==0 else 8841346379470739
            bottom=121184893994365433 if sky==0 else 68363492438065433
            check(r==F(top,471468040800000000) and -u==F(bottom,471468040800000000),
                  "inputs to the formal numerical corollaries")
            print("exact",r,-u,-r/u)
    print("PASS")

if __name__=="__main__":
    run()
