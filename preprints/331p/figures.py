"""Draw the figures of the paper from data/. Usage: python3 figures.py"""
import json
from pathlib import Path
import matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt,numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent;D=HERE/"data";OUT=HERE/"figures"
blue,orange,green="#1F6FD0","#D4551A","#00A07F";ink,slate,light,pale="black","black","#DDDDDD","#B0B0B0"
plt.rcParams.update({"font.family":"serif","font.serif":["cmr10"],"mathtext.fontset":"cm","axes.formatter.use_mathtext":True,"axes.unicode_minus":False,"font.size":9.4,"axes.labelsize":9.4,"axes.labelcolor":ink,"text.color":ink,"xtick.color":slate,"ytick.color":slate,"axes.edgecolor":slate,"axes.linewidth":.6,"axes.spines.top":False,"axes.spines.right":False,"xtick.labelsize":8.6,"ytick.labelsize":8.6,"legend.frameon":False,"legend.fontsize":8.6,"pdf.fonttype":42,"xtick.major.width":.6,"ytick.major.width":.6})
FIN=json.load(open(D/"final.json"));EX=json.load(open(D/"extra.json"));SC=EX["scale"]
NAME={"A":"A","F1":"G = M","F2":"I = P = S","F3":"J","F5":"R","F6":"E = K","O":"O","F4":"F = N","H=Q":"H = Q","B":"B","C":"C"}
WHEN={"icxa01":2015.985,"icxa02":2015.99,"id3f01":2016.12,"idaq01":2017.12,"idaq02":2017.18,"idnt04":2018.37,"idnta2":2018.40,"idnta3":2018.40,"idnt06":2018.42,"idnt54":2018.50,"idnt55":2018.50}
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


def save(fig,name):OUT.mkdir(exist_ok=True);lettering(fig);fig.savefig(OUT/(name+".pdf"),metadata={"CreationDate":None,"ModDate":None});plt.close(fig)
def tracks():
    """Place of every linked body along the trail, in units of the distance of A, at three epochs."""
    p=pd.read_csv(D/"final-positions.csv");a=p[p.body=="A"].set_index("visit");rows={}
    for r in p.itertuples():
        if r.visit in a.index:u=a.loc[r.visit,["e","n"]].to_numpy(float);rows.setdefault(r.body,[]).append((r.visit,(r.e*u[0]+r.n*u[1])/(u@u)))
    Y={"icxa01":0,"idaq01":1,"idnta2":2,"idnta3":2,"idnt54":3};LET={"F1":("G","M",""),"F2":("I","P","S"),"F3":("J","",""),"F4":("F","N",""),"F5":("","","R"),"F6":("E","K",""),"O":("","O",""),"H=Q":("H","Q",""),"A":("A","A","A","A"),"B":("B","B","B","B"),"C":("C","C","C","C")}
    fig=plt.figure(figsize=(6.22,2.9));ax=fig.add_axes([.155,.15,.835,.74]);main={"A","F1","F2","F3","F5","F6","O"}
    for k,q in rows.items():
        d={}
        for v,f in q:
            if v in Y:d.setdefault(Y[v],[]).append(f)
        y=sorted(d);x=[np.mean(d[i]) for i in y];c=blue if k in main else orange if k in ("F4","H=Q") else slate
        ax.plot(x,y,color=c,lw=1.5,zorder=2,solid_capstyle="round")
        for i,f in zip(y,x):
            let=LET[k][i] if i<len(LET[k]) else "";ax.plot(f,i,"o",ms=6.6,color=c if let else "white",mec=c if not let else "white",mew=1.2 if not let else .8,zorder=3)
            if let:
                dx={("B",0):-.028,("C",0):.03,("B",1):-.028,("C",1):.03,("B",2):-.028,("C",2):.03,("I",0):.03,("A",0):-.032,("H",0):.012,("P",1):.02,("A",1):.0,("Q",1):-.01,("S",2):.028,("A",2):-.022,("B",3):-.028,("C",3):.03}.get((let,i),0)
                ax.text(f+dx,i+.17,let,ha="center",va="bottom",fontsize=8,bbox=dict(fc="white",ec="none",pad=.6),zorder=4)
    for f,i,l in ((.157,0,"D"),(.255,1,"L")):ax.plot(f,i,"o",ms=5.4,color=pale,mec="white",mew=.8,zorder=3);ax.text(f+(-.035 if l=="D" else .035),i-.13,l,ha="center",va="top",fontsize=8,color=slate)
    ax.plot(0,-.62,"*",ms=9,color=ink,clip_on=False);ax.text(.045,-.62,"331P itself",fontsize=7.4,va="center")
    ax.set(xlim=(-.68,1.72),ylim=(-.8,3.45),xlabel="Place along the trail (distance of A = 1)",yticks=[0,1,2,3]);ax.set_yticklabels(["Dec 2015","Feb 2017","May 2018","Jul 2018\n(test)"]);ax.tick_params(axis="y",length=0);ax.spines["left"].set_visible(False)
    for i in range(4):ax.axhline(i,color=light,lw=.7,zorder=0)
    h=[plt.Line2D([],[],color=c,lw=1.5,marker="o",ms=5.5,mec="white") for c in (blue,orange,slate)]+[plt.Line2D([],[],color=slate,lw=0,marker="o",ms=5.5,mfc="white",mec=slate)]
    fig.legend(h,["left in June 2011","left later","left slowly, date not fixed","seen here, no published letter"],loc="upper center",ncol=4,bbox_to_anchor=(.55,1.01),handletextpad=.3,columnspacing=.9,handlelength=1.6,fontsize=8.2);save(fig,"tracks")
def lag():
    """Launch date that appears without gravity, against speed."""
    a={r["k"]:r for r in EX["apparent"] if not r["with"]};L={(r["mass"],r["k"]):r["days"] for r in EX["lag"]};fig=plt.figure(figsize=(6.22,2.55));ax=fig.add_axes([.088,.165,.62,.79]);ax.axhline(0,color=slate,lw=.8,ls=(0,(4,2.5)),zorder=1)
    for m,c,mk in (("published",orange,"D"),("fit",blue,"s")):
        pts=sorted((FIN["body "+k]["speed"],L[m,k]) for k in a);ax.plot(*zip(*pts),mk,ms=6 if mk=="D" else 5.6,mfc="white",mec=c,mew=1.4,zorder=3)
    for k,r in a.items():
        s=FIN["body "+k]["speed"];ax.errorbar(s,r["days"],yerr=[[SC*(r["days"]-r["dlo"])],[SC*(r["dhi"]-r["days"])]],fmt="o",ms=5.8,color=ink,mec="white",mew=.8,lw=1.3,zorder=4)
        if k!="F3":ax.annotate(NAME[k].split(" = ")[0] if k!="F1" else "G",(s,r["days"]),(5,6),textcoords="offset points",fontsize=8)
    ax.annotate("J",(FIN["body F3"]["speed"],a["F3"]["days"]),(6,2),textcoords="offset points",fontsize=8);ax.set(xlim=(3.4,15.4),ylim=(-95,62),xlabel="Speed after escape (cm/s)",ylabel="Apparent launch, days from 20 June");ax.yaxis.labelpad=1
    h=[plt.Line2D([],[],color=ink,lw=0,marker="o",ms=5.8,mec="white"),plt.Line2D([],[],lw=0,marker="s",ms=5.6,mfc="white",mec=blue,mew=1.4),plt.Line2D([],[],lw=0,marker="D",ms=6,mfc="white",mec=orange,mew=1.4)]
    fig.legend(h,["Measured, gravity ignored","Expected for one\nlaunch day and a mass\nof $6.5\\times10^{11}$ kg","The same for the\nmass assumed so far,\n$3\\times10^{12}$ kg"],loc="upper left",bbox_to_anchor=(.715,.95),labelspacing=.9,handletextpad=.4);save(fig,"lag")
def launch():
    """Launch speeds seen face on, and the strength of the hidden sources against date and tilt."""
    F=pd.read_csv(D/"final-search.csv");F=F[(F.Z>6)&~((abs(F.f15+.19)<.02)&(abs(F.p15-.12)<.05))];fig=plt.figure(figsize=(6.22,2.9));ax=fig.add_axes([.075,.135,.43,.82]);x,y=.2926,.0339;e1=np.array([1.,0.,x]);e1/=np.linalg.norm(e1);n=np.array([x,y,-1.]);n/=np.linalg.norm(n);e2=np.cross(n,e1);e2*=np.sign(e2[1])
    for r in (5,10,15):ax.add_patch(plt.Circle((0,0),r,fill=False,color=light,lw=.8,zorder=0));ax.text(r*np.cos(np.radians(-62)),r*np.sin(np.radians(-62)),f"{r}",fontsize=7,color=slate,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=.8))
    for v in F[["vr","vt","vn"]].to_numpy():ax.plot(v@e1,v@e2,"o",ms=5.4,mfc="white",mec=blue,mew=1.2,zorder=3)
    off={"A":(6,-9),"F1":(5,5),"F2":(-6,5),"F3":(6,3),"F5":(5,-11),"F6":(5,4),"O":(6,-3)}
    for k,d in off.items():
        b=FIN["body "+k];v=np.array([b["vr"],b["vt"],b["vn"]]);p=(v@e1,v@e2);ax.plot([0,p[0]],[0,p[1]],color=blue,lw=1.1,zorder=2);ax.plot(*p,"o",ms=6.4,color=blue,mec="white",mew=.8,zorder=4);ax.annotate({"F1":"G","F2":"I","F3":"J","F5":"R","F6":"E"}.get(k,k),p,d,textcoords="offset points",fontsize=8,ha="right" if d[0]<0 else "left")
    ax.plot(0,0,"*",ms=9,color=ink,zorder=5);ax.set(xlim=(-16.5,16.5),ylim=(-15.5,15.5),aspect="equal",xlabel="Away from the Sun (cm/s)",ylabel="Along the orbit (cm/s)");ax.yaxis.labelpad=-3
    s=pd.read_csv(D/"final-scan.csv");s["d"]=(pd.to_datetime(s.date)-pd.Timestamp("2011-06-20")).dt.days;q=s[np.isclose(s.x,.2926)].sort_values("d");b=fig.add_axes([.625,.625,.365,.325]);b.plot(q.d,q.power,"o-",ms=3.6,color=blue,lw=1.4);b.set(xlabel="Launch date, days from 20 June 2011",ylim=(0,38),yticks=[0,15,30]);b.xaxis.labelpad=1
    t=s[(s.date=="2011-06-20")].sort_values("x");c=fig.add_axes([.625,.135,.365,.325]);c.plot(t.x,t.power,"o-",ms=3.6,color=blue,lw=1.4);c.set(xlabel="Tilt of the launch plane (slope)",ylim=(0,38),yticks=[0,15,30]);c.xaxis.labelpad=1
    fig.text(.572,.545,"Summed strength of the unknown sources",rotation=90,ha="center",va="center",fontsize=8);save(fig,"launch")
def stamps():
    f=np.load(D/"stamps.npz");n=len(f["Z"]);fig=plt.figure(figsize=(6.22,1.62));w=.0915;h=w*6.22/1.62;c=21
    for i in range(n):
        for j,(key,y) in enumerate((("stamps",.475),("moved",.03))):
            a=fig.add_axes([.075+.0928*i,y,w*.965,h*.965]);z=f[key][i];m=z.shape[0]//2;a.imshow(z[m-c:m+c+1,m-c:m+c+1],origin="lower",cmap="Greys",vmin=-1.5,vmax=7.5,interpolation="nearest");a.set_xticks([]);a.set_yticks([])
            for s in a.spines.values():s.set_visible(True);s.set_color(pale)
            if j==0:a.set_title(f"{f['Z'][i]:.1f}",fontsize=7.6,pad=2.5)
    fig.text(.066,.475+h*.48,"On the\norbit",ha="right",va="center",fontsize=7.4);fig.text(.066,.03+h*.48,"Shifted",ha="right",va="center",fontsize=7.4);save(fig,"stamps")
if __name__=="__main__":
    for g in (tracks,lag,launch,stamps):g();print("drawn",g.__name__)
