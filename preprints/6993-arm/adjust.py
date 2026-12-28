"""Propose filters for the per-exposure WCS. Verify separately with refined.py."""
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import maximum_filter
from paired import ROOT, reference, smooth, Z
from check import footprint, shifted, K, P, W, M, Y, WIDTH

def residual(grid, psf, target, inside, drift):
    sample = fftconvolve(grid/W,psf/P,mode="same")
    a = np.where(inside,sample,0.)
    g = target/P
    loss = a-g
    if drift:
        pairs = [(0,0),(-1,0),(1,0),(0,1),(0,-1)]
        for i,p in pairs:
            left = shifted(a,0,i,100)
            right = shifted(g,0,p,100)
            for j,q in pairs:
                np.maximum(loss,(shifted(left,1,j,100)-shifted(right,1,q,100))/10000,out=loss)
    return loss

def solve(family):
    directory = ROOT/"data"
    with np.load(directory/"individual.npz") as position:
        image = {j:position[j] for j in ("span","coefficient","sample")}
    with np.load(directory/"measurement.npz") as z, np.load(directory/(family+".npz")) as extra:
        image["flux"] = z["flux"]
        image["weights"] = extra["weights"]
        grids,weights,pixels = footprint(image,filters=2)
        optics = (extra if family=="many" else z)["optics"].astype(np.int64)
        kernels = extra["blur"].astype(np.int64)
    positive,goal,inside = reference(ROOT/"refined",slabs=24)
    where = image["sample"].astype(np.int64).cumsum()
    start = np.r_[0,np.cumsum(image["span"].astype(np.int64))[:-1]]
    mass = np.bincount(where,weights=image["coefficient"]/M,minlength=WIDTH**2).reshape(WIDTH,WIDTH)
    losses = np.zeros_like(grids,dtype=float)
    for psf,k in zip(optics,kernels,strict=True):
        for i,t in enumerate((goal,-positive)):
            r = residual(grids[i],psf,smooth(t,k),inside,i==0)
            np.maximum(losses[i],r,out=losses[i])
    print("loss",family,losses.max((1,2)),losses.sum((1,2)),(losses>1e-12).sum((1,2)))
    # A vertex keeps at least .99**2 of its own response for every drift
    # pair. Lower all detector weights feeding its 5x5 core by at least
    # (excess + guard) / (.98 times common core coverage). Rounding,
    # other nodes and the exterior are checked anew by refined.py.
    core = np.min(optics[:,K-2:K+3,K-2:K+3],axis=0)/P
    coverage = fftconvolve(mass,core,mode="same")
    assert coverage[inside].min()>.07
    updated = []
    for i,r in enumerate(losses):
        need = np.where(r>1e-12,(r+5e-8)/(.98*np.maximum(coverage,1e-8)),0.)
        bound = maximum_filter(need,size=5)
        correction = np.maximum.reduceat(bound.ravel()[where],start)
        updated.append(weights[i]-np.ceil(correction*W).astype(np.int64))
    revised = np.array(updated)
    print("revised",family,(revised/W)@(pixels/Y)*Z/positive.sum())
    return revised.astype(np.int32)

if __name__=="__main__":
    with np.load(ROOT/"data/adjusted.npz") as results:
        for family in ("refined","many"):
            np.testing.assert_array_equal(solve(family),results[family])
    print("PASS")
