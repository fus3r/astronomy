"""Verify the paired measurement with 24 slabs and a quarter mas displacement.

The unknown light distribution can have a different optical response for each
radially symmetric component. Each component keeps its response around a ring.
"""
from fractions import Fraction as F
import sys
import numpy as np
from paired import ROOT, Z, reference, smooth
from check import K, W, P, Y, WIDTH, check, convolution, drift, linear, footprint

def run(many=False):
    filename=ROOT/("data/many.npz" if many else "data/refined.npz")
    with np.load(ROOT/"data/measurement.npz",allow_pickle=False) as image, \
         np.load(filename,allow_pickle=False) as extra:
        with np.load(ROOT/"data/individual.npz") as coordinates:
            data={j:coordinates[j] for j in ("span","coefficient","sample")}
        data["flux"]=image["flux"]
        with np.load(ROOT/"data/adjusted.npz") as revised:
            data["weights"]=revised["many" if many else "refined"]
        check(np.all(data["weights"]<=extra["weights"]),"downward correction")
        if "--uncorrected" in sys.argv:
            # Negative control. This earlier choice should fail the displacement test.
            data["weights"]=extra["weights"]
        grids,weights,pixels=footprint(data,filters=2)
        optics=(extra if many else image)["optics"].astype(np.int64)
        labels=list(extra["names"]) if many else ["all","solar"]
        if many:
            check(len(set(labels))==len(labels)==45 and labels[:2]==["all","solar"]
                  and np.array_equal(optics[:2],image["optics"]),"broader optical family")
        kernels=extra["blur"].astype(np.int64)
    check(optics.shape==(len(labels),2*K+1,2*K+1) and optics.min()>=0 and
          np.all(optics.sum(axis=(1,2))==P),"point responses")
    check(kernels.shape==(len(labels),16,17) and kernels.min()>=0 and
          np.all(kernels.sum(axis=(1,2))<=(104*P//100 if many else P+32)),"nonnegative compact kernels")
    positive,goal,reach=reference(ROOT/"refined",slabs=24)
    count=int(positive.sum())
    check(count>0,"normalization")
    inside=np.pad(reach,K)
    ext_max=np.zeros((WIDTH+2*K,WIDTH+2*K),dtype=np.int64)
    for label,psf,k in zip(labels,optics,kernels,strict=True):
        targets=(smooth(goal,k),smooth(-positive,k))
        print(label,"kernel mass",F(int(k.sum()),P))
        for n,(a,g) in enumerate(zip(grids,targets,strict=True)):
            check(np.count_nonzero(g[~reach])==0 and np.abs(g).max()<=104*P//100+1200,"support")
            response=convolution(a,psf)
            if n==0:
                drift(response[K:K+WIDTH,K:K+WIDTH],g,reach,scale=100)
            excess=response-np.pad(g*W,K)
            high=int(excess[inside].max())
            ext=excess[~inside]
            peak=int(ext.max())
            mass=sum(map(int,ext[ext>0]))
            print(("signed","negative upper")[n],"interior high",high,
                  "exterior peak",peak,"exterior sum",mass,"normalized",float(F(mass*Z,count*W*P)))
            check(high<=0,"optical inequality")
            if n==1: check(peak<=0,"upper outside")
            else: np.maximum(ext_max,excess,out=ext_max)
    mass=sum(map(int,ext_max[ext_max>0]))
    print("exterior across profiles",int(ext_max.max()),mass,"normalized",float(F(mass*Z,count*W*P)))
    terms=[linear(w,pixels) for w in weights]
    print("scaled central area",count,"integer flux products and detector weight sums",terms)
    for sky in (0,42000,100000,103272,117140,192307):
        d,u=(F((v-sky*a)*Z,W*Y*count) for v,a in terms)
        check(u<0,"positive denominator")
        print("sky",sky,"signed",float(d),"upper",float(-u),"ratio",float(-d/u))
        if not many and sky==0:
            check((d,-u)==(F(53353351630787,3840000271200000),
                           F(4030307532509303,16000001130000000)),"inputs to Sector.no_sky")
        if not many and sky==100000:
            check((d,-u)==(F(83467867290787,3840000271200000),
                           F(6767708994427909,48000003390000000)),"inputs to Sector.sky_tenth")
        if many and sky==0:
            check((d,-u)==(F(2989001710400351,384000027120000000),
                           F(487707803458111,1920000135600000)),"inputs to Sector.wide_no_sky")
        if many and sky==100000:
            check((d,-u)==(F(2305663149700117,128000009040000000),
                           F(272987532869611,1920000135600000)),"inputs to Sector.wide_sky_tenth")
        if sky in (0,100000):
            print("exact",d,-u,-d/u)
    print("PASS")

if __name__=="__main__":
    run("--many" in sys.argv)
