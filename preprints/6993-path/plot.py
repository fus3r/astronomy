"""Plot weighted detector light above the four paths on the same angular scale."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/"code"))
from bendstack import image

x,y,field,curves = image(HERE/"data"/"bendstack.npz")
plt.rcParams.update({"font.size":9,"axes.spines.right":False,"axes.spines.top":False,
                     "axes.edgecolor":"#485669","axes.labelcolor":"#1c344d",
                     "text.color":"#1c344d","pdf.fonttype":42})
fig, (a,b) = plt.subplots(2,1,figsize=(6.3,3.95),sharex=True,sharey=True)
fig.subplots_adjust(left=.126,bottom=.139,right=.972,top=.89,hspace=.31)
a.set_title("A    Stacked light in ZTF images", loc="left", y=1.04, fontsize=10, weight="bold")
a.imshow(field,extent=(x[0]-.005,x[-1]+.005,y[0]-.1,y[-1]+.1),origin="lower",
         aspect="auto",cmap="cividis",vmin=-3,vmax=9,interpolation="nearest")
bar=fig.colorbar(a.images[0],cax=a.inset_axes([.675,1.08,.32,.052]),
                 orientation="horizontal",ticks=[-3,0,3,6,9],extend="both")
bar.ax.xaxis.set_ticks_position("top")
bar.ax.tick_params(labelsize=7,pad=1,length=2)
b.set_title("B    Paths",loc="left",fontsize=10,weight="bold")
for key, label, c, dash in [
    ("kick","Impulse K","#913d18","-"),("square","Acceleration Q","#674797","-."),
    ("lag","Variable date L","#00675f","-"),("fast","Fast launch F","#1565ab","--")]:
    b.plot(x,curves[key],color=c,lw=1.45,label=label,ls=dash)
b.set_xlim(.4,4.2)
b.set_ylim(-21,7)
b.set_xticks(np.arange(.5,4.1,.5))
b.set_yticks([-20,-15,-10,-5,0,5])
b.set_xlabel("Projected distance along tail (million km)")
for ax in [a,b]:
    ax.set_ylabel("Offset (arcsec)")
    ax.tick_params(labelsize=8, length=3)
    for i in [2,3,4]:
        ax.axvline(i,ls=":",color="white" if ax==a else "#97a2af",lw=.8,alpha=.72)
b.grid(axis="y",color="#e8ecef",lw=.52)
b.legend(ncol=4,frameon=False,bbox_to_anchor=(1.017,1.01),loc="lower right",
         handlelength=2.3,columnspacing=1.0,handletextpad=.4,fontsize=7.6)
fig.savefig(HERE/"paths.pdf",dpi=220,metadata={"CreationDate":None,"Creator":"Riad Darwish"})
