"""Rebuild both coadds, the interpolation stencils and the exposure subsets.

Start from the 36 calibrated FLC images, before background subtraction.
The optical profiles, weights and orbit constraints are separate inputs.
"""
from pathlib import Path
from hashlib import sha256
import warnings
import csv
import numpy as np
from scipy import ndimage, sparse
from scipy.interpolate import RectBivariateSpline
from astropy.io import fits
from astropy.wcs import WCS
from paired import reference, Z
from foreground import combined, exposures

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

def sources():
    with (DATA/"mast.csv").open() as f:
        ids = [r for r in csv.DictReader(f) if r["level"]=="flc" and r["name"].startswith("ifzj01")]
    assert len(ids)==36 and len({r["file"] for r in ids})==36
    return ids

def centroid(a):
    box = ndimage.gaussian_filter(a[220:290,220:290],1)
    j,i = np.unravel_index(box.argmax(),box.shape)
    j,i = j+220,i+220
    p = a[j-3:j+4,i-3:i+4]
    dy,dx = ndimage.center_of_mass(np.maximum(0,p-.03*p.max()))
    return j+dy-3,i+dx-3

def grid(hdu):
    w = WCS(hdu[1].header,hdu)
    j,i = np.mgrid[0:513:16,0:513:16]
    r,d = w.all_pix2world(i,j,0)
    r0,d0 = w.all_pix2world([[256.,256.]],0)[0]
    east = (r-r0)*np.cos(np.deg2rad(d0))*3600
    north = (d-d0)*3600
    theta = np.deg2rad(74.412)
    c,s = np.cos(theta),np.sin(theta)
    return [RectBivariateSpline(j[:,0],i[0],values)(np.arange(512),np.arange(513))
            for values in (s*east+c*north,c*east-s*north)]

def coordinate(g,center):
    return [a-ndimage.map_coordinates(a,np.array(center)[:,None],order=1)[0] for a in g]

def stencil(x,y,p):
    u = x/.025 + 400
    v = (y+.010)/.025 + 400
    i,j = np.floor(u).astype(int),np.floor(v).astype(int)
    columns = np.arange(len(u))
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<800
    pieces = []
    for dx in (0,1):
        for dy in (0,1):
            area = (u-i if dx else 1-(u-i))*(v-j if dy else 1-(v-j))
            pieces.append(sparse.csr_matrix((p*area,((j+dy)*801+i+dx,columns)),shape=(801**2,len(u))))
    return sum(pieces[1:],pieces[0])

def pointing(paths,g):
    frames,valid,centers,exposure,level,noise = [],[],[],[],[],[]
    errors = []
    for path in paths:
        with fits.open(path) as h:
            t = h[0].header["EXPTIME"]
            assert h[1].header["BUNIT"]=="ELECTRONS" and h[0].header["FILTER"]=="F350LP"
            a = h[1].data.astype(float)/t
            ok = (h[3].data==0) & np.isfinite(a)
            y,x = centroid(a)
            j,i = np.indices(a.shape)
            sky = a[ok & (np.abs(np.hypot(j-y,i-x)-208)<20)]
            bg = np.median(sky)
            level.append(bg)
            noise.append(1.4826*np.median(np.abs(sky-bg)))
            errors.append(h[2].data.astype(float)/t)
            frames.append(a)
            valid.append(ok)
            centers.append((y,x))
            exposure.append(t)
    a = np.stack(frames)
    dt,bg,sd = [np.array(x)[:,None,None] for x in (exposure,level,noise)]
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="All-NaN slice encountered")
        median = np.nanmedian(np.where(valid,a-bg,np.nan),axis=0)
    err = np.sqrt(sd**2+np.maximum(0,median)/dt+(.15*median)**2)
    keep = valid & (np.abs(a-bg-median)<4.5*err)
    within = np.hypot(*coordinate(g,np.mean(centers,axis=0)))<=9.45
    base = (keep.sum(axis=0)>=9) & within
    keep = keep[:,base]
    numer = np.where(keep,a[:,base],0)
    w = dt[:,0,0,None]*keep
    w = w/w.sum(axis=0)
    flux = (numer*w).sum(axis=0)
    shift = []
    A = None
    B = None
    coords = []
    variance = np.where(keep,np.array(errors)[:,base]*w,0.)**2
    for i,center in enumerate(centers):
        u,v = (q[base] for q in coordinate(g,center))
        anchor = np.array([u[0],v[0]])
        if i==0:
            origin = anchor
        shift.append(np.rint(1e6*(anchor-origin)).astype(int))
        with fits.open(paths[i]) as h:
            grid_i = grid(h)
        x,y = (q[base] for q in coordinate(grid_i,center))
        coords.append(np.stack([x,y]))
        print(path.name,"maximum shifts in arcsec",np.abs(u-x).max(),np.abs(v-y).max())
        group = stencil(x,y,w[i])
        B = group if B is None else B+group
        group = stencil(u,v,w[i])
        A = group if A is None else A+group
    A.eliminate_zeros()
    B.eliminate_zeros()
    return flux,keep,numer,np.array(shift),np.array(exposure)/5,A,B,coords,variance

def verify(data,key,test):
    if not np.array_equal(data[key],test):
        raise ValueError(f"{key} differs in {np.count_nonzero(data[key]!=test)} entries")
    print("Matched",key,test.shape,flush=True)

def pack(mats):
    m = sparse.hstack(mats,format="csc")
    m.sort_indices()
    coefficients = np.rint(m.data*1e8).astype(np.int64)
    start = m.indptr[:-1]
    count = np.diff(m.indptr)
    largest = np.maximum.reduceat(coefficients,start)
    address = np.arange(len(coefficients))
    first = np.minimum.reduceat(np.where(coefficients==np.repeat(largest,count),address,len(address)),start)
    coefficients[first] += 10**8-np.add.reduceat(coefficients,start)
    return dict(span=count,sample=np.diff(m.indices,prepend=0),coefficient=coefficients)

def build(work,cache):
    paths = []
    for source in sources():
        path = (cache if cache else work)/source["file"]
        if not cache:
            import requests
            r = requests.get("https://mast.stsci.edu/api/v0.1/Download/file",
                             params={"uri":"mast:HST/product/"+source["file"]},timeout=120)
            r.raise_for_status()
            path.write_bytes(r.content)
        if sha256(path.read_bytes()).hexdigest()!=source["sha256"]:
            raise ValueError(f"Different calibration or file for {path.name}")
        paths.append(path)
    with fits.open(paths[0]) as h:
        g = grid(h)
    parts = [pointing(paths[:18],g),pointing(paths[18:],g)]
    flux,keep,values,shifts,times,mats,individual,coords,variance = zip(*parts)
    with np.load(DATA/"exposure.npz") as e:
        verify(e,"split",np.array(len(flux[0])))
        verify(e,"times",np.stack(times))
        verify(e,"delta",np.stack(shifts))
        verify(e,"mask",np.packbits(np.hstack(keep),axis=0,bitorder="little"))
    with np.load(DATA/"measurement.npz") as d:
        verify(d,"flux",np.rint(np.concatenate(flux)*1e6))
        for key,test in pack(mats).items():
            verify(d,key,test)
        mean = combined(d)
    with np.load(DATA/"individual.npz") as d:
        for key,test in pack(individual).items():
            verify(d,key,test)
    # Differences relative to the archived common-map reconstruction, in microarcseconds.
    shifts = [[],[]]
    with np.load(DATA/"exposure.npz") as e:
        for j,i,_,_,_,x,y in exposures(e,mean):
            diff = coords[j][i]*1e6-np.stack([x,y])
            assert np.max(np.abs(diff))<400
            shifts[j].append(np.rint(diff).astype(np.int16))
    offset = {f"group{j}":np.array(part) for j,part in enumerate(shifts)}
    np.savez_compressed(work/"offset.npz",**offset)
    if (DATA/"offset.npz").exists():
        with np.load(DATA/"offset.npz") as z:
            for key,v in offset.items():
                verify(z,key,v)
    positive,_,_ = reference(ROOT/"refined",slabs=24)
    weights = []
    for family in ["refined","many"]:
        with np.load(DATA/"adjusted.npz") as z:
            weights.append(z[family][0].astype(float)/1e8 * (Z/positive.sum()))
    start = 0
    groups = []
    noise = []
    for j in range(2):
        tags = (2**np.arange(18) @ keep[j]).astype(int)
        unique,index = np.unique(tags,return_inverse=True)
        for family,w in zip((2,45),weights):
            for i,frame in enumerate(values[j]):
                filt = w[start:start+len(tags)]
                sums = np.bincount(index,weights=filt*frame)
                noise.append((family,j,i,float(variance[j][i] @ (filt**2))))
                groups.extend((family,j,i,int(mask),float(q)) for mask,q in zip(unique,sums))
        start += len(tags)
    with (work/"pixel-groups.csv").open("w") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["profiles","pointing","index","mask","weighted_rate"])
        writer.writerows(groups)
    with (work/"variance.csv").open("w") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["profiles","pointing","index","variance"])
        writer.writerows(noise)

if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path,help="New directory for output and optional downloads")
    parser.add_argument("--cache",type=Path,help="Directory with the FLC files listed in data/mast.csv")
    args = parser.parse_args()
    args.work.mkdir()
    build(args.work,args.cache)
    for name in ("pixel-groups.csv","variance.csv"):
        if (DATA/name).exists():
            old = np.loadtxt(DATA/name,delimiter=",",skiprows=1)
            new = np.loadtxt(args.work/name,delimiter=",",skiprows=1)
            np.testing.assert_allclose(new,old,atol=2e-12,rtol=1e-10)
            print("Matched",name)
