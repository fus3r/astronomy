"""Per-exposure off-trail surface brightness from HST WFC3/UVIS detector pixels."""
from pathlib import Path
import numpy as np
from astropy.io import fits
import csv, sys, warnings, argparse
from hashlib import sha256
ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"
sys.path.insert(0,str(ROOT.parent/"6993-arm"))
from detector import centroid, grid, coordinate, sources

K=.06771353169191358
bands=[(2.4,3.8),(5.2,6.6),(7.8,9.1)]
variants={"base":(30,bands), "wide":(40,bands), "close":(20,bands),
          "inner":(30,[(1.8,3.2),(4.5,6.),(7.8,9.1)]),
          "outer":(30,[(3.,4.2),(5.6,7.),(7.8,9.1)])}
blur=(0,.1,.2,.3,.4,.5)

def average(x,y,r,brightness,area,lo,hi,deg):
    # Uniform target moments on a continuous annulus outside the two wedges.
    angle=np.deg2rad(deg)
    use=(r>=lo)&(r<hi)&(abs(y)>=r*np.sin(angle))
    a,b=x[use]/hi,y[use]/hi
    B=np.column_stack([np.ones(len(a)),a,b,a*a,a*b,b*b])
    f=.5-np.sin(2*angle)/(2*np.pi-4*angle)
    t=(1+(lo/hi)**2)/2
    target=np.array([1.,0.,0.,f*t,0.,(1.-f)*t])
    w=area[use]/area[use].sum()
    M=B.T*w
    weights=w*(1+B@np.linalg.solve(M@B,target-M.sum(axis=1)))
    if weights.min()<=0 or max(abs(B.T@weights-target))>2e-12:
        raise ValueError("Nonpositive weights or moment mismatch")
    return weights@brightness[use], B.T@weights, weights, r[use]

def measure(index,dt,coords,im,mask,pam):
    x,y=coords
    xv,xu=np.gradient(x)
    yv,yu=np.gradient(y)
    area=abs(xu*yv-xv*yu)
    surface=(im*pam/area)[mask]
    x,y,area=x[mask],y[mask],area[mask]
    r=np.hypot(x,y)
    for case,(deg,annuli) in variants.items():
        t=np.array([(lo**2+hi**2)/2 for lo,hi in annuli])
        lam=(t[2]-t[1])/(t[2]-t[0])
        coef=np.array([lam,-1.,1-lam])
        resp=np.zeros(len(blur))
        m=np.zeros(6)
        row=dict(index=index,seconds=dt,case=case,lam=lam)
        for k,((lo,hi),c) in enumerate(zip(annuli,coef)):
            level,p,w,rad=average(x,y,r,surface,area,lo,hi,deg)
            row["level"+str(k)]=level
            row["npix"+str(k)]=len(rad)
            m+=c*p*np.array([1,hi,hi,hi*hi,hi*hi,hi*hi])
            for i,delta in enumerate(blur):
                resp[i]+=c*(w@(1./(rad+np.sign(c)*delta)))/(2*np.pi*K)
        row["leak"]=abs(m).max()
        row["contrast"]=sum(c*row["level"+str(k)] for k,c in enumerate(coef))
        for d,h in zip(blur,resp):
            row["bound"+str(int(10*d))]=h
        yield row

def run(folder):
    pam=np.load(DATA/"pam.npy")
    files=sources()
    for start in [0,18]:
        frames=[]
        for rec in files[start:start+18]:
            source=folder/rec["file"]
            if sha256(source.read_bytes()).hexdigest()!=rec["sha256"]:
                raise ValueError(source)
            with fits.open(source) as hd:
                dt=hd[0].header["EXPTIME"]
                assert hd[1].header["BUNIT"]=="ELECTRONS"
                assert hd[0].header["FLUXCORR"]=="COMPLETE"
                assert abs(hd[1].header["PHOTFLAM"]/5.248008e-20-1)<1.e-4
                a=hd[1].data.astype(float)/dt
                good=(hd[3].data==0)&np.isfinite(a)
                center=centroid(a)
                j,i=np.indices(a.shape)
                sky=a[good&(abs(np.hypot(j-center[0],i-center[1])-208)<20)]
                level=np.median(sky)
                noise=1.4826*np.median(abs(sky-level))
                frames.append((dt,a,good,level,noise,coordinate(grid(hd),center)))
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message="All-NaN slice encountered")
            med=np.nanmedian([np.where(g,a-b,np.nan) for t,a,g,b,s,c in frames],axis=0)
        accepted=[]
        for t,a,g,b,s,c in frames:
            err=np.sqrt(s**2+np.maximum(0,med)/t+(.15*med)**2)
            accepted.append(g&(abs(a-b-med)<4.5*err))
        common=np.sum(accepted,axis=0)>=9
        for j,(t,a,g,b,s,c) in enumerate(frames):
            yield from measure(start+j,t,c,a,accepted[j]&common,pam)

def get_images(folder):
    import requests
    folder.mkdir(parents=True,exist_ok=True)
    for r in sources():
        file=folder/r["file"]
        if file.exists():
            continue
        url="https://mast.stsci.edu/api/v0.1/Download/file"
        data=requests.get(url, params={"uri":"mast:HST/product/"+r["file"]},timeout=120)
        data.raise_for_status()
        if sha256(data.content).hexdigest()!=r["sha256"]:
            raise ValueError(f"Different file for {file.name}")
        file.write_bytes(data.content)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path,help="Directory containing the 36 FLC files")
    parser.add_argument("--download",action="store_true",help="Fetch missing files from MAST")
    parser.add_argument("--export",action="store_true",help="Write the reference table")
    args=parser.parse_args()
    if args.download:
        get_images(args.folder)
    rows=list(run(args.folder))
    path=DATA/"measurements.csv"
    if args.export:
        with path.open("w") as f:
            out=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
    with path.open() as f:
        for record,saved in zip(rows,csv.DictReader(f),strict=True):
            for name,value in record.items():
                if name=="case":
                    assert saved[name]==value
                else:
                    np.testing.assert_allclose(value,float(saved[name]),atol=2e-8,rtol=2e-7)
    print("Matched",len(rows),"measurements from 36 exposures")
