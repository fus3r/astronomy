"""Reproduce the figures from archival projections and display stacks."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator
from matplotlib import dates as md
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT/"data"
def table(name):
    return pd.read_csv(DATA/(name+".csv"))

sea,orange,slate,ink = "#006c68","#ae4222","#546477","#142c40"
plt.rcParams.update({"font.size":8.2,"axes.labelsize":8.5,"axes.spines.right":False,
    "axes.spines.top":False,"axes.linewidth":.55,"xtick.major.width":.5,"ytick.major.width":.5,
    "axes.edgecolor":slate,"text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,
    "ytick.color":ink,"axes.titleweight":"bold","axes.titlelocation":"left","axes.titlesize":9.2,
    "pdf.fonttype":42,"legend.frameon":False,"legend.fontsize":7.8})

def save(fig,key):
    fig.savefig(ROOT/"figures"/(key+".pdf"),dpi=320,metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)

def sky():
    colors = LinearSegmentedColormap.from_list("flux",
        ["#07122a","#0b344b","#167476","#93c9ab","#f4e3a9","#fff9ed"])
    fig,axes = plt.subplots(3,1,figsize=(6.12,4.35),sharex=True)
    fig.subplots_adjust(left=.095,right=.974,bottom=.115,top=.934,hspace=.42)
    with np.load(DATA/"sky.npz") as s:
        for i,(ax,image,title) in enumerate(zip(axes,s["fields"],[
            "a   Earlier passage, 32 frames","b   Earlier passage with an artificial tail",
            "c   Active passage, 31 frames"],strict=True)):
            art=ax.imshow(image*1000,extent=[s["x"][0],s["x"][-1],s["y"][0],s["y"][-1]],
                       origin="lower",aspect="auto",cmap=colors,vmin=-.8,vmax=3.)
            ax.set(yticks=[-10,0,10],xticks=[10,20,30,40,50,60,70,80,90,100],xlim=(10,105),ylim=(-14,14))
            ax.set_title(title,pad=3.5)
            if i<2:ax.tick_params(axis="x",length=0)
    axes[1].set_ylabel('Across track (arcsec)')
    axes[-1].set_xlabel('Distance along the predicted direction (arcsec)')
    c = fig.colorbar(art,cax=fig.add_axes([.708,.973,.265,.014]),orientation="horizontal",ticks=[0,1,2,3])
    c.ax.tick_params(labelsize=6.9,length=1.6,pad=1.)
    save(fig,"sky")

def dates():
    tr = table("flipforecast")
    tr = tr[tr.block.isin(["east","turn","west"])].copy()
    tr["date"] = pd.to_datetime(tr.night)
    accepted = set(table("frames").tag)
    fig,axes = plt.subplots(2,1,figsize=(6.12,3.54),sharex=True)
    fig.subplots_adjust(left=.12,right=.977,bottom=.151,top=.916,hspace=.39)
    for ax,col,desc in zip(axes,["ang","x75"],["a   Direction at β = 0.006","b   Projected length at β = 0.075"],strict=True):
        ax.set_title(desc,pad=4)
        ax.axvspan(pd.Timestamp("2021-02-13"),pd.Timestamp("2021-02-24"),color="#f5eee7")
        ax.grid(axis="y",lw=.48,color="#d8e0e5")
        d=tr[~tr.tag.isin(accepted)]
        ax.scatter(d.date,d[col],s=13,facecolors="white",edgecolors=slate,lw=.6,zorder=3)
        for group,c in [("east",sea),("west",orange)]:
            d=tr[(tr.block==group)&tr.tag.isin(accepted)]
            ax.scatter(d.date,d[col],s=13,c=c,lw=0,zorder=4)
    axes[0].set(ylabel="Angle (deg)",yticks=[60,120,180,240],ylim=(35,268))
    axes[0].text(.14,.37,"Eastward",color=sea,transform=axes[0].transAxes,weight="bold")
    axes[0].text(.85,.58,"Westward",color=orange,transform=axes[0].transAxes,weight="bold")
    axes[1].axhline(10.,ls="--",color=slate,lw=.7)
    axes[1].text(.025,.16,"Inner edge of the fit",color=slate,transform=axes[1].transAxes)
    axes[1].set(ylabel="Arcsec",yticks=[0,20,40,60,80],ylim=(-2,83),xlabel="UTC date in 2020–21")
    axes[1].xaxis.set_major_locator(md.DayLocator(bymonthday=[1,15]))
    axes[1].xaxis.set_major_formatter(md.DateFormatter("%d %b"))
    save(fig,"dates")

def checks():
    fig,axs = plt.subplots(1,2,figsize=(6.12,2.52))
    fig.subplots_adjust(left=.09,right=.978,bottom=.213,top=.857,wspace=.31)
    left,right=axs
    left.set_title("a   On-track recovery")
    d=table("recovery")
    for shift,q in d.groupby("shift"):
        left.plot(q.fraction,q.change,color=sea,marker="o",ms=2.8,lw=.9)
    left.plot([0,1],[0,.77877],color=slate,lw=.8,ls="--")
    left.text(.085,.86,"Input amplitude",transform=left.transAxes,color=slate)
    left.text(.57,.15,"Recovered",transform=left.transAxes,color=sea,weight="bold")
    left.set(xticks=[0,.2,.4,.6,.8,1.],ylim=(-.024,.82),yticks=[0,.2,.4,.6,.8],
             xlabel="Fraction of reference added",ylabel="Change in amplitude")
    right.set_title("b   Minimum response ratio")
    s=table("daily-smooth")
    for key,c,title in [(1,sea,"Fitted motion"),(0,orange,"Zero mean")]:
        z=s[s.normal==key]
        right.plot(z["shift"],z.minimum,label=title,color=c,lw=1.3)
    v=table("mixture")
    q=v[(v["sample"]=="r")&(v["shift"]!="all")]
    right.scatter(q["shift"].astype(int),q.min_ratio,s=16,facecolor="white",edgecolor=sea,lw=.85,zorder=4)
    right.axhline(.01357087/.76730267,color=slate,lw=.85,ls="--")
    right.text(-27,.034,"Measured ratio",color=slate)
    right.set(xticks=[-30,-15,0,15,30],xlabel="Release offset (days)",ylim=(0,.44),yticks=[0,.1,.2,.3,.4])
    right.legend(loc="upper left",labelspacing=.13,handlelength=1.6,borderpad=.22)
    for ax in axs:
        ax.grid(axis="y",color="#d8e0e5",lw=.5)
        ax.set_axisbelow(True)
    save(fig,"checks")

def scores():
    fig,axs = plt.subplots(1,2,figsize=(6.12,2.64))
    fig.subplots_adjust(left=.083,right=.975,bottom=.2,top=.862,wspace=.275)
    ax,bx=axs
    base=table("daily-scores")
    ax.set_title("a   Rotated directions")
    for choice,color,label in [("whole",sea,"Full repeat"),("half",orange,"Half strength")]:
        d=base[base.test==choice]
        z=d[d.angle!=0]
        ax.scatter(z.angle,z.score,c=color,s=8,alpha=.84,linewidth=0,label=label)
        q=d[d.angle==0].iloc[0]
        ax.scatter([0],[q.score],c=color,s=35,marker="D",linewidth=0)
        ax.text(16,q.score-.23,f"{q.score:.2f}",weight="bold",color=color)
    ax.set(xlabel="Rotation (deg)",ylabel="Directional score",xticks=[-180,-90,0,90,180],
           yticks=[-2,0,2,4,6,8],ylim=(-3,9))
    ax.legend(loc="upper left",bbox_to_anchor=(0,1.035),handletextpad=.1,handlelength=.8,labelspacing=.3,fontsize=7.1)
    bx.set_title("b   Drop one date and refit")
    drop=table("daily-drop")
    x=np.arange(len(drop))+1
    bx.scatter(x,drop.score-100*drop.penalty,s=10,c=sea,lw=0)
    bx.axvline(13.5,color=slate,lw=.7,ls="--")
    bx.set(ylim=(6.2,8.0),yticks=[6.4,6.8,7.2,7.6,8.0],xticks=[1,10,20,30,41],
           xlabel="Omitted date in time order")
    bx.text(.163,.095,"Earlier",transform=bx.transAxes,color=slate)
    bx.text(.56,.095,"2026",transform=bx.transAxes,color=slate)
    for a in axs:
        a.grid(axis="y",color="#d8e0e5",lw=.5)
        a.set_axisbelow(True)
    save(fig,"scores")

if __name__=="__main__":
    sky()
    dates()
    checks()
    scores()
