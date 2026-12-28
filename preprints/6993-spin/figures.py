"""Rebuild the three manuscript figures offline."""
import os
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
from matplotlib.dates import DateFormatter
from datetime import datetime

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT/"data")
sys.path.insert(0,str(ROOT/"code"))
from tessblind import predictions, gains

plt.rcParams.update({"font.family":"serif","font.serif":["DejaVu Serif"],
                     "font.size":8,"mathtext.fontset":"cm","axes.linewidth":.6,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"xtick.major.size":2.5,"ytick.major.size":2.5})
blue,red,gray = "#234E77","#AE4728","#5F6771"

def save(fig,name):
    for ax in fig.axes:
        ax.grid(axis="y",lw=.4,color="#D6DBDF")
        ax.set_axisbelow(True)
    fig.savefig(ROOT/"figures"/(name+".pdf"),metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)

def nightly():
    dates = pd.read_csv("dates.csv")
    day = pd.to_datetime(dates.date)
    fig,(a,b) = plt.subplots(1,2,figsize=(6.1,2.38),gridspec_kw={"width_ratios":[1.35,1]})
    fig.subplots_adjust(bottom=.215,left=.088,right=.975,top=.88,wspace=.50)
    a.axvspan(datetime(1996,1,1),datetime(2009,1,1),color="#EBF0F6",zorder=-3)
    for col,name,color in [("zero","Constant",gray),("pro","Prograde",blue)]:
        a.step(day,(dates[col]-dates.retro).cumsum(),color=color,lw=1.2,label=name,where="post")
    a.axhline(0,color="black",lw=.5)
    a.set_xticks([datetime(t,1,1) for t in (1996,2003,2010,2017,2025)])
    a.xaxis.set_major_formatter(DateFormatter("%Y"))
    a.set_ylabel("Accumulated advantage (mag)")
    a.legend(loc="upper left",frameon=False,fontsize=7.5)
    a.set_title("a   Error saved by retrograde rotation",loc="left",fontsize=8.5)
    e = pd.read_csv("era.csv")
    g = pd.read_csv("sensitivity.csv")
    t = pd.concat([e,g.iloc[:1]],ignore_index=True)
    b.axvline(0,color=gray,lw=.6)
    for i,c in enumerate([blue,blue,blue,red]):
        r = t.iloc[i]
        b.plot([r.pro_lo*1000,r.pro_hi*1000],[i,i],color=c,lw=1.2)
        b.scatter(r.pro_gap*1000,i,color=c,s=14)
    b.set(xlim=(-2,46),xticks=[0,10,20,30,40],ylim=(3.55,-.55))
    b.set_yticks(range(4),["1996–08","2009–25","Pooled","Triples"])
    b.set_xlabel("Advantage over prograde (mmag)")
    b.set_title("b   Mean difference by date",loc="left",fontsize=8.5)
    save(fig,"nights")

def transfer():
    fig,axes = plt.subplots(1,3,figsize=(6.15,2.50),sharey=True)
    fig.subplots_adjust(left=.113,bottom=.35,top=.88,right=.99,wspace=.085)
    ref = pd.read_csv("aliases.csv").iloc[0]
    for ax,sec in zip(axes,["44","45","92"]):
        num = np.zeros((3,24))
        den = np.zeros(24)
        for path in sorted(Path(".").glob("lc"+sec+"*.csv.gz")):
            d = pd.read_csv(path)
            d = d[d.okC]
            jd = d.jd.values
            m,geo = predictions(jd)
            amp,imp,s,y,X,w,xy,xx = gains(jd,d.fluxC.values,d.sigC.values**-2,m)
            phase = (ref.rate*(geo.t.values-2458700)+np.arctan2(geo.y.values,geo.x.values)/(2*np.pi))%1.
            bins = np.floor(24*phase).astype(int)
            for k,v in enumerate([y,amp[0]*X[:,0],amp[1]*X[:,1]]):
                num[k] += np.bincount(bins,weights=w*v,minlength=24)
            den += np.bincount(bins,weights=w,minlength=24)
        x = (np.arange(24)+.5)/24
        z,r,p = num/den
        ax.axhline(0,color="#C1C1C1",lw=.6)
        ax.plot(x,r,color=blue,lw=1.25,label="Retrograde")
        ax.plot(x,p,color=red,lw=1.2,ls="--",label="Prograde")
        ax.scatter(x,z,s=9,color="#242424",zorder=4,label="Measured")
        ax.set_title("Sector "+sec,fontsize=9)
        ax.set_xticks([.0,.25,.5,.75,1.],["0",".25",".5",".75","1"])
        ax.set_xlim(-.04,1.04)
    axes[0].set_ylabel(r"Flux residual ($e^{-}\,\mathrm{s}^{-1}$)")
    fig.text(.55,.17,"Rotational phase (turns)",ha="center")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",frameon=False,ncol=3)
    save(fig,"tess")

def aliases():
    fig,(a,b) = plt.subplots(1,2,figsize=(6.1,2.18),gridspec_kw={"width_ratios":[1.27,1]})
    fig.subplots_adjust(left=.085,right=.98,top=.85,bottom=.24,wspace=.20)
    p = pd.read_csv("profiles.csv")
    x = (24/p.rate-3.897)*3600
    for ax in (a,b):
        for label,color in [("retro",blue),("pro",red)]:
            ax.plot(x,100*p["double_"+label],color=color,lw=.85 if ax==a else 1.1,
                    label="Retrograde" if label=="retro" else "Prograde")
        ax.set_ylim(-.3,20)
    a.set(xlim=(-23,23),ylabel="Reduction (%)")
    a.set_title("a   Local period search",loc="left",fontsize=8.5)
    b.set_title("b   The two largest peaks",loc="left",fontsize=8.5)
    b.set_xlim(-2.95,.75)
    b.legend(fontsize=7,frameon=False,loc="upper center",bbox_to_anchor=(.46,1.0))
    fig.text(.54,.038,"Period minus 3.897 h (seconds)",ha="center")
    save(fig,"period")

if __name__=="__main__":
    nightly()
    transfer()
    aliases()
