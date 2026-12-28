"""Draw the four figures of the paper from data/. Usage: python3 figures.py"""
import os,sys
from pathlib import Path
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt,numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent;OUT=Path(os.environ.get("IMPOSTORS_OUT",HERE))/"figures"
sys.path.insert(0,str(HERE))
from replay import windows,orbit,geometry,analyze
from summary import load,DATA
blue,orange,green="#1F6FD0","#D4551A","#00A07F";ink,slate,light,pale="black","black","#DDDDDD","#B0B0B0"
plt.rcParams.update({"font.family":"serif","font.serif":["cmr10"],"mathtext.fontset":"cm","axes.formatter.use_mathtext":True,"axes.unicode_minus":False,"font.size":9.4,"axes.labelsize":9.4,"axes.labelcolor":ink,"text.color":ink,"xtick.color":slate,"ytick.color":slate,"axes.edgecolor":slate,"axes.linewidth":.6,"axes.spines.top":False,"axes.spines.right":False,"xtick.labelsize":8.6,"ytick.labelsize":8.6,"legend.frameon":False,"legend.fontsize":8.6,"pdf.fonttype":42,"xtick.major.width":.6,"ytick.major.width":.6})
GROW = 1.16
MATH = {'−': r'$-$', '±': r'$\pm$', '°': r'$^{\circ}$', '×': r'$\times$', '″': r"$^{\prime\prime}$", '<': '$<$', '>': '$>$', '–': '-'}


def lettering(fig):
    """Labels in the type of the text. Computer Modern lacks some signs, so math mode draws them."""
    def clean(t):
        part = t.split('$')
        part[::2] = [''.join(MATH.get(c, c) for c in p) for p in part[::2]]
        return '$'.join(part)
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            f = axis.get_major_formatter()
            if hasattr(f, 'seq'):
                f.seq = [clean(t) for t in f.seq]
            named = getattr(getattr(f, 'func', None), 'args', ())
            if named:
                named[0].update({k: clean(t) for k, t in named[0].items()})
        for t in [ax.title, ax._left_title, ax._right_title, *ax.texts]:
            t.set_fontsize(t.get_fontsize() * GROW)
        for t in [ax.title, ax._left_title, ax._right_title, *ax.texts, ax.xaxis.label, ax.yaxis.label]:
            t.set_text(clean(t.get_text()))
        if ax.get_legend():
            for t in ax.get_legend().get_texts():
                t.set_text(clean(t.get_text()))
    for t in fig.texts:
        t.set_fontsize(t.get_fontsize() * GROW)
        t.set_text(clean(t.get_text()))


def save(fig,name):
    OUT.mkdir(parents=True,exist_ok=True);lettering(fig);fig.savefig(OUT/(name+".pdf"),metadata={"CreationDate":None,"ModDate":None});plt.close(fig)
def partial(sid):
    """Measured and expected widths of each pass, after removing the instrument terms from both."""
    from gefit import measure,response,design,choose
    o=orbit(sid);v=geometry(windows(sid),o);q,c,r=analyze(v,o);band=choose(o);B=design(v);x=response(o.two*v.u.to_numpy(),v.pitch.to_numpy(),band)
    w=1/np.sqrt(1+(r/(1.8*q["rms"]))**2);b=np.linalg.lstsq(B*np.sqrt(w)[:,None],x*np.sqrt(w),rcond=1e-9)[0];xp=x-B@b;yp=r+q["gain"]*xp
    d=pd.DataFrame(dict(t=v.tid,x=xp,y=yp,w=w)).groupby("t").apply(lambda g:pd.Series(dict(x=np.average(g.x,weights=g.w),y=np.average(g.y,weights=g.w))),include_groups=False);return d,q
def example(pair,planet,names):
    fig=plt.figure(figsize=(6.22,2.55))
    for k,(sid,col,title) in enumerate(((pair,orange,names[0]),(planet,blue,names[1]))):
        d,q=partial(sid);a=fig.add_axes([.088+.5*k,.175,.40,.665]);m=np.nanquantile(abs(d.x),.995)*1.12;g=np.array([-m,m]);Y=max(m*1.05,np.nanquantile(abs(d.y),.985)*1.15)
        a.axhline(0,color=slate,lw=1.,ls=(0,(4,2.5)),zorder=1);a.plot(g,g,color=slate,lw=1.,zorder=1);a.plot(d.x,d.y,"o",ms=2.6,color=pale,mec="none",zorder=2)
        e=np.quantile(d.x,np.linspace(0,1,9));i=np.clip(np.searchsorted(e,d.x,side="right")-1,0,7)
        b=pd.DataFrame(dict(i=i,x=d.x.to_numpy(),y=d.y.to_numpy())).groupby("i").agg(x=("x","mean"),y=("y","median"),s=("y",lambda z:1.2533*1.4826*np.median(abs(z-np.median(z)))/np.sqrt(len(z))))
        a.errorbar(b.x,b.y,yerr=b.s,fmt="o",ms=5.4,color=col,mec="white",mew=.8,lw=1.1,zorder=4);a.set(xlim=g,ylim=(-Y,Y),xlabel="Extra width expected of an equal pair (mas$^2$)")
        if k==0:a.set_ylabel("Extra width measured (mas$^2$)",labelpad=1)
        a.set_title(title,loc="left",fontsize=8.2,color=ink,pad=15);a.text(0,1.035,f"gain {q['gain']:.2f} ± {q['se']:.2f}".replace("-","−"),transform=a.transAxes,fontsize=7.4,color=slate)
        s=m/Y*a.get_position().height*2.55/(a.get_position().width*6.22);a.text(m*.60,m*.60+.05*Y,"pair",rotation=np.degrees(np.arctan(s)),rotation_mode="anchor",ha="center",va="bottom",fontsize=7.4,color=slate);a.text(m*.97,-(.05 if k==0 else .33)*Y,"dark companion",ha="right",va="top",fontsize=7.4,color=slate)
    save(fig,"example")
def decision(d):
    fig=plt.figure(figsize=(6.22,2.75));a=fig.add_axes([.088,.155,.60,.79]);c=d[d.covered&d.se.between(.004,1.)]
    s=np.geomspace(.004,1,200);y0,y1=.0055,.62
    a.fill_betweenx(s,np.full_like(s,-1.2),.4-3*s,color=blue,alpha=.07,lw=0);a.fill_betweenx(s,np.maximum(.4,3*s),2.3,color=orange,alpha=.08,lw=0)
    rest=c[~c.planet&~c.sb2];a.plot(rest.gain,rest.se,"o",ms=2.2,color=pale,mec="none",zorder=2,label="Other candidates")
    p=c[c.planet];a.plot(p.gain,p.se,"o",ms=5.2,color=blue,mec="white",mew=.8,zorder=4,label="Known planet systems");q=c[c.sb2];a.plot(q.gain,q.se,"D",ms=5.4,color=orange,mec="white",mew=.8,zorder=5,label="Marked double-lined")
    a.set_yscale("log");a.set(xlim=(-.75,1.75),ylim=(y1,y0),xlabel="Gain (0 for a dark companion, about 1 for a pair)",ylabel="Standard error of the gain");a.set_yticks([.01,.03,.1,.3],["0.01","0.03","0.1","0.3"]);a.minorticks_off()
    a.text(-.71,.0066,"cleared",fontsize=8,color=ink,va="center");a.text(1.71,.0066,"pair",fontsize=8,color=ink,ha="right",va="center");a.text(-.71,.5,"undecided",fontsize=8,color=ink,va="center",bbox=dict(fc="white",ec="none",pad=1.2),zorder=6)
    h,l=a.get_legend_handles_labels();fig.legend([h[i] for i in (1,2,0)],[l[i] for i in (1,2,0)],loc="upper left",bbox_to_anchor=(.70,.955),handletextpad=.3,labelspacing=.7)
    f=lambda x,lab:f"{lab}\n{int(x.clear.sum())} cleared, {int(x.pair.sum())} pair{'s' if x.pair.sum()!=1 else ''},\n{len(x)-int(x.clear.sum())-int(x.pair.sum())} undecided"
    u=d[d.covered&d.fresh];fig.text(.712,.60,f(u[u.planet],"Known planet systems"),fontsize=7.4,va="top",linespacing=1.5);fig.text(.712,.38,f(u[u.sb2],"Marked double-lined"),fontsize=7.4,va="top",linespacing=1.5);save(fig,"decision")
def spectra(d,limit=.2):
    z=d[(d.se<limit)&(d.rv_e_best<limit)&d.covered&d.rv_verdict.isin(["twin","cleared","undecided"])];fig=plt.figure(figsize=(6.22,2.6));a=fig.add_axes([.088,.165,.40,.79])
    for lab,x,col,mk in (("Cleared by the images",z[z.clear],blue,"o"),("Pair in the images",z[z.pair],orange,"D"),("Undecided in the images",z[~z.clear&~z.pair],pale,"o")):
        a.errorbar(x.gain,x.rv_best,xerr=x.se,yerr=x.rv_e_best,fmt=mk,ms=4.4 if col!=pale else 3.4,color=col,mec="white",mew=.6,elinewidth=.5,ecolor=col,alpha=1.,zorder=3 if col!=pale else 2,label=lab)
    a.plot([-.4,1.5],[-.4,1.5],color=slate,lw=.8,zorder=1);a.set(xlim=(-.45,1.5),ylim=(-.45,2.),xlabel="Gain from the images",ylabel="Gain from the spectra",xticks=[0,.5,1,1.5],yticks=[0,.5,1,1.5]);a.legend(loc="upper left",bbox_to_anchor=(-.02,1.03),handletextpad=.2,labelspacing=.35)
    b=fig.add_axes([.60,.165,.39,.79]);g=d[d.rv_verdict.isin(["twin","cleared","undecided"])&(d.rv_e_doppler<.5)];e=np.linspace(-1.,2.,31)
    for x,col,lab in ((g[g.clear],blue,"cleared by the images"),(g[g.pair],orange,"pair in the images")):
        w=1/(x.rv_e_doppler**2+.1**2);h,_=np.histogram(x.rv_doppler.clip(-.99,1.99),e,weights=w/w.sum());b.stairs(h,e,color=col,lw=1.6,fill=False,label=f"{len(x)} stars, {lab}")
    b.set(xlim=(-.8,1.8),xlabel="Gain from the Doppler shift alone",ylabel="Weighted share of stars");b.set_ylim(0,b.get_ylim()[1]*1.22);b.legend(loc="upper right",handlelength=1.3,labelspacing=.35,bbox_to_anchor=(1.02,1.03));save(fig,"spectra")
def shares():
    f=pd.read_csv(DATA/"fractions.csv").set_index("group");rows=[("All wide systems","wide, all"),("Red, BP−RP > 1.8","wide, BP-RP > 1.8"),("Bluer","wide, BP-RP < 1.8"),None,("Below 0.1","wide, p_dark 0-0.1"),("0.1 to 0.5","wide, p_dark 0.1-0.5"),("0.5 to 0.9","wide, p_dark 0.5-0.9"),("0.9 to 0.99","wide, p_dark 0.9-0.99"),("Above 0.99","wide, p_dark 0.99-1")]
    fig=plt.figure(figsize=(6.22,2.45));a=fig.add_axes([.20,.165,.50,.75]);y=0;T=[];L=[]
    for r in rows:
        if r is None:y+=.75;a.text(-.345,y-.02,"Published probability\nof a dark companion",transform=a.get_yaxis_transform(),fontsize=7.4,color=slate,va="center",ha="center",rotation=0,alpha=0);continue
        if r[1] in f.index:
            q=f.loc[r[1]];a.plot([100*q.lo,100*q.hi],[y,y],color=orange,lw=2.,solid_capstyle="round",zorder=2);a.plot(100*q.share,y,"o",ms=6.4,color=orange,mec="white",mew=.9,zorder=3);a.plot(100*q.upper,y,"|",ms=9,mew=1.5,color=slate,zorder=3)
            a.text(1.03,y,f"{int(q.pair)} pairs, {int(q.cleared)} cleared of {int(q.n)}",transform=a.get_yaxis_transform(),fontsize=7.4,va="center",color=slate)
        T.append(y);L.append(r[0]);y+=1
    a.set_yticks(T,L);a.set(ylim=(y-.4,-.6),xlim=(0,70),xlabel="Share that are pairs (%)");a.tick_params(axis="y",length=0);a.grid(axis="x",color=light,lw=.6);a.set_axisbelow(True);a.spines["left"].set_visible(False)
    a.text(-.02,T[3]-.78,"By published probability of a dark companion",transform=a.get_yaxis_transform(),fontsize=7.4,color=ink,ha="left",va="center");save(fig,"shares")
if __name__=="__main__":
    d=load();pick=d.set_index("key").source_id
    example(int(pick["Gaia-ASOI-06856"]),int(pick["Gaia-ASOI-00073"]),("Gaia-ASOI-06856, listed at 2.6 Jupiter masses","GJ 876, a known planet system"));decision(d);spectra(d);shares()
