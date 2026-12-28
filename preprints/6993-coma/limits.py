"""Recompute the sunlight calibration, balanced contrasts and conditional budgets."""
import numpy as np
from math import erfc, pi, sqrt
from astropy.io import fits
import csv, argparse
from rings import DATA, variants, K

def calibration():
    band=np.genfromtxt(DATA/"F350LP.csv",names=True,delimiter=",")
    for row in csv.DictReader((DATA/"comascale.csv").open()):
        sun=fits.getdata(DATA/(row["sun"]+".fits"),1)
        w=np.union1d(band["Wavelength"],sun["WAVELENGTH"].astype(float))
        f=np.interp(w,sun["WAVELENGTH"],sun["FLUX"])
        t=w*np.interp(w,band["Wavelength"],band["Transmission"],left=0,right=0)
        rate=np.trapezoid(f*t,x=w)/np.trapezoid(t,x=w)/5.248008e-20
        delta=float(row["delta"])*14959787070000.
        value=(2*float(row["rh"])*delta)**2/(rate*delta*pi/648000.)
        np.testing.assert_allclose(value,float(row["cm"]),rtol=1.e-10)
        if row["sun"]=="sun_reference_stis_002":
            np.testing.assert_allclose(value,K,rtol=1.e-10)

def summarize(case,raw,part):
    d=raw[raw["case"]==case]
    if part=="A":
        d=d[:18]
    if part=="B":
        d=d[18:]
    w=d["seconds"]**2
    v=d["contrast"]
    q=d["bound0"]
    inner=variants[case][1][0][0]
    h=q-erfc(inner/(sqrt(2)*.8))/(2*pi*K*inner)
    if min(h)<=0 or max(d["leak"])>5e-12:
        raise ValueError(case)
    ave=lambda x: np.average(x,weights=w)
    # Exposure resampling keeps duration counts fixed within each pointing.
    rng=np.random.default_rng(20261228)
    samples=np.zeros((10000,len(w)),dtype=int)
    for position in (0,1):
        for seconds in np.unique(d["seconds"]):
            select=(d["index"]//18==position)&(d["seconds"]==seconds)
            n=select.sum()
            if n:
                samples[:,select]=rng.multinomial(n,[1/n]*n,size=len(samples))
    vb=samples@(w*v)/(samples@(w*h)*.8)
    lo,hi=np.percentile(vb,[2.5,97.5])
    drop=(w@v-w*v)/(.8*(w@h-w*h))
    # At 75 cm and r=0.8 the null requires at least this much missing contrast.
    margin=w*(75*.8*h-v)
    ordered=np.sort(margin)[::-1]
    limit=len(w)
    for j in range(len(w)):
        if sum(ordered[j:])<=0:
            limit=j-1
            break
    return dict(case=case,part=part,exposures=len(d),contrast=ave(v),
                ideal_response=ave(q),lower=ave(h),ideal_cm=ave(v)/ave(q),
                core80_cm=ave(v)/(.8*ave(h)),lo=lo,hi=hi,
                drop_min=min(drop),drop_max=max(drop),remove=limit,
                missing=75*.8*ave(h)-ave(v),fraction75=ave(v)/(75*ave(h)),
                shift03_cm=ave(v)/ave(d["bound3"]),
                shift05_cm=ave(v)/ave(d["bound5"]))

def figure(raw,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d=raw[raw["case"]=="base"]
    w=d["seconds"]**2
    center=np.array([(a*a+b*b)/2 for a,b in variants["base"][1]])
    means=np.array([np.average(d["level"+str(k)],weights=w) for k in range(3)])
    print("Ring means",means,"Squared radii",center)
    c,e="#135d70","#b44b20"
    plt.rcParams.update({"font.size":9,"axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#81919b","pdf.fonttype":42})
    fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.7),layout="constrained")
    a.plot(center[[0,2]],means[[0,2]],"--",color=c,lw=1.3)
    a.scatter(center,means,color=c,s=26)
    a.plot([center[1]]*2,[means[1],means[1]+rows[0]["contrast"]],color=e,lw=2)
    a.text(center[1]+2,means[1]+2,"4.64",color=e,va="center")
    a.set(xlim=(0,80),xlabel="Mean squared radius (arcsec²)",
          ylabel="Rate (electrons s⁻¹ arcsec⁻²)")
    a.set_title("A    Three off-trail bands",loc="left",fontsize=10)
    r=np.linspace(.2,1,200)
    v,h=rows[0]["contrast"],rows[0]["lower"]
    for error,col,label in [(0,c,"No extra error"),(2,e,"2 units of error")]:
        b.plot(100*r,(v+error)/(h*r),label=label,c=col,lw=1.7)
    b.axhline(75,c="#5d6871",ls=":",lw=1)
    b.text(99,80,"75 cm",ha="right",color="#5d6871")
    b.set(xlim=(20,100),ylim=(0,180),xlabel="Narrow component (%)",ylabel="Upper budget (cm)")
    b.set_title("B    Effect of the optical model",loc="left",fontsize=10)
    b.legend(fontsize=7.6,frameon=False)
    for ax in [a,b]:
        ax.tick_params(labelsize=8)
    fig.savefig(DATA.parent/"profile.pdf",metadata={"CreationDate":None,"Creator":"Riad Darwish"})

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--export",action="store_true")
    args=p.parse_args()
    calibration()
    raw=np.genfromtxt(DATA/"measurements.csv",names=True,delimiter=",",dtype=None,encoding="utf-8")
    rows=[summarize(k,raw,part) for k in variants for part in ["all","A","B"]]
    file=DATA/"limits.csv"
    if args.export:
        with file.open("w") as f:
            writer=csv.DictWriter(f, fieldnames=rows[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with file.open() as f:
        for x,y in zip(rows,csv.DictReader(f),strict=True):
            for k,v in x.items():
                if type(v) is str:
                    assert y[k]==v
                else:
                    np.testing.assert_allclose(v,float(y[k]),atol=1e-8,rtol=1e-8)
    print("Checked solar calibration and",len(rows),"conditional budgets")
    figure(raw,rows)
