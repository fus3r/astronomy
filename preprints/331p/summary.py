"""Write the numbers and tables of the paper from data/. Usage: python3 summary.py"""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.interpolate import RectBivariateSpline
from scipy.stats import chi2
HERE=Path(__file__).resolve().parent;D=HERE/"data";load=lambda f:json.load(open(D/f))
fin,ex,sun=load("final.json"),load("extra.json"),load("sun.json");M={}
MAIN=["A","F1","F2","F3","F5","F6","O"];VOL=4/3*np.pi*771.**3/1e11
def put(k,v):M["n"+k[0].upper()+k[1:]]=str(v)
best=fin["all seven"];dof=fin["dof"];s2=best["chi2"]/dof;put("chi",f"{best['chi2']:.0f}");put("dof",dof);put("scale",f"{s2**.5:.1f}")
# joint fit of density and date, errors scaled so that chi-square per degree of freedom is one
r=pd.read_csv(D/"final-mass.csv");rho=np.linspace(1,1600,1600);T=np.arange(r.t.min(),r.t.max(),.05)
C={k:RectBivariateSpline(np.sort(g.rho.unique()),np.sort(g.t.unique()),g.pivot(index="rho",columns="t",values="chi2").to_numpy(),kx=3,ky=3)(rho,T) for k,g in r.groupby("k")}
def fit(S):
    c=sum(C[k] for k in S);m=c.min(1);i=int(np.argmin(m));ok=rho[m<m[i]+3.84*s2];t=c.min(0);w=T[t<t.min()+3.84*s2];return dict(mass=rho[i]*VOL,lo=ok.min()*VOL,hi=ok.max()*VOL,zero=(m[0]-m[i])/s2,old=(m[-1]-m[i])/s2,t=T[int(np.argmin(t))],dlo=w.min(),dhi=w.max())
a=fit(MAIN);b=fit([k for k in MAIN if k!="O"]);j=fit([k for k in MAIN if k!="F3"])
iso=lambda t:(pd.Timestamp("2000-01-01T12:00")+pd.Timedelta(float(t-2451545.),unit="D")).strftime("%-d June")
cases=[load(f"sunmass{x}.json") for x in ("0","0.1","-0.1")]
put("mass",f"{a['mass']:.1f}");put("massLo",f"{min([a['lo']]+[c['all seven']['lo'] for c in cases]):.1f}");put("massHi",f"{max([a['hi']]+[c['all seven']['hi'] for c in cases]):.1f}")
put("massStatLo",f"{a['lo']:.1f}");put("massStatHi",f"{a['hi']:.1f}");put("zeroCost",f"{a['zero']:.0f}");put("oldCost",f"{a['old']:.0f}")
sunm=[c["all seven"]["mass"] for c in cases];put("sunLo",f"{min(sunm):.1f}");put("sunHi",f"{max(sunm):.1f}")
put("massNoO",f"{b['mass']:.1f}");put("massNoOLo",f"{b['lo']:.1f}");put("massNoOHi",f"{b['hi']:.1f}");put("zeroNoO",f"{b['zero']:.1f}");put("oldNoO",f"{b['old']:.0f}")
put("massNoJ",f"{j['mass']:.1f}");put("share",f"{a['mass']/(1600*VOL):.2f}");put("dateLo",iso(a["dlo"]));put("dateHi",iso(a["dhi"]))
put("oldMass",f"{1600*VOL/10:.1f}")
# what one date costs, and the share of J
own={x["k"]:x for x in ex["apparent"] if x["with"]};app={x["k"]:x for x in ex["apparent"] if not x["with"]}
cost=(best["chi2"]-sum(x["chi2"] for x in own.values()))/s2;put("oneDate",f"{cost:.1f}");put("oneDateP",f"{chi2.sf(cost,6):.2f}")
cj=(fin["body F3"]["chi2"]-own["F3"]["chi2"])/s2;put("jCost",f"{cj:.1f}");put("jP",f"{chi2.sf(cj,1):.3f}");put("jDays",f"{own['F3']['days']:.0f}")
f=lambda k:f"{app[k]['days']:.1f}".replace("-","$-$")
for k,n in (("F2","I"),("F5","R"),("F6","E"),("A","A"),("O","O"),("F1","G")):put("app"+n,f(k))
# size and brightness that go with the mass
for q,n in ((1600,"Low"),(2500,"High")):
    R=(3*a["mass"]*1e11/(4*np.pi*q))**(1/3);put("radius"+n,f"{R/10*10:.0f}");put("albedo"+n,f"{.05*(771/R)**2:.2f}")
P=fin["plane A F2 F5 F6"];q=fin["plane A F1 F2 F3 F5 F6 O"];put("tilt",f"{P['tilt']:.1f}");put("ra",f"{P['ra']:.1f}");put("dec",f"{P['dec']:.1f}");put("lon",f"{P['lon']:.1f}");put("lat",f"{P['lat']:.1f}");put("planeChi",f"{P['chi2']/s2:.1f}")
put("planeAll",f"{q['chi2']/s2:.1f}");put("planeAllP",f"{chi2.sf(q['chi2']/s2,5):.3f}")
off=lambda k:f"{P['off'][k][0]:.1f}".replace("-","$-$")+rf"\,$\pm$\,{P['off'][k][1]*s2**.5:.1f}"
for k,n in (("F1","G"),("F3","J"),("O","O"),("H=Q","H"),("F4","F")):put("off"+n,off(k))
# chains and chance
L=pd.read_csv(D/"letters.csv").sort_values("red");put("triples",len(L));put("sixWorst",f"{L.red.iloc[5]:.1f}");put("next",f"{L.red.iloc[6]:.1f}")
sh=pd.DataFrame(sun["rows"]);sh=sh[sh.trans.abs()<.2];put("sunO",f"{sh[sh.k=='O']['shift'].abs().max():.0f}")
NAME={"A":"A","F2":"I = P = S","F5":"R","F6":"E = K","F1":"G = M","O":"O","F3":"J","H=Q":"H = Q","F4":"F = N"}
let={"F1":0,"F2":3,"F5":2,"F6":1,"F3":4,"F4":5};J=pd.read_csv(D/"test-july.csv").set_index("fragment");J6=pd.read_csv(D/"test6-july.csv").set_index("fragment")
july={"A":f"{J.sn.A:.1f}","F2":f"{J.sn.F2:.1f}$^{{*}}$","F5":f"{J.sn.F5:.1f}","F6":f"{J6.sn.F6:.1f}","F1":f"{J.sn.F1:.1f}","O":"2.5$^{\\dagger}$","F3":f"{J.sn.F3:.1f}","H=Q":"1.6, missed","F4":f"{J.sn.F4:.1f}"}
rows=[]
for k in ("A","F2","F5","F6","F1","O","F3","H=Q","F4"):
    z=fin["body "+k];c=f"{L.chi2.iloc[let[k]]:.1f} / {L.dof.iloc[let[k]]}" if k in let else "";d={"H=Q":"late July 2011","F4":"early April 2012","F3":"June to mid-August 2011"}.get(k,"20 June 2011");rows.append(f"{NAME[k]} & {c} & {july[k]} & {z['speed']:.1f} & {off(k)} & {d}\\\\")
(HERE/"bodies.tex").write_text("\n".join(rows)+"\n")
w=pd.read_csv(D/"forecast.csv");w=w[w.date=="2027-01-22"];known=[("A","A"),("F2","I = P = S"),("F5","R"),("F6","E = K"),("F1","G = M"),("O","O"),("F3","J"),("F4","F = N")];put("windowDist",f"{min(ex['window']['distance']):.1f}")
S=pd.read_csv(D/"final-search.csv");S=S[(S.Z>6)&~((abs(S.f15+.19)<.02)&(abs(S.p15-.12)<.05))].reset_index(drop=True);new=w[w.body.str.startswith("new")].reset_index(drop=True);put("newN",len(S));n=f"{sum(sum(v>6 for v in t) for t in load('final-null.json'))/len(load('final-null.json')):.2f}";put("newFalse",n)
A=[f"{b} & {x.east:.1f} & {x.north:.1f}" for a_,b in known for x in w[w.body==a_].itertuples()];B=[f"n{i+1} & {S.Z[i]:.1f} & {S.speed[i]:.1f} & {x.east:.1f} & {x.north:.1f}" for i,x in enumerate(new.itertuples())]
A+=[" & & "]*(len(B)-len(A));(HERE/"forecast.tex").write_text("\n".join(f"{x} & & {y}\\\\" for x,y in zip(A,B)).replace("-","$-$")+"\n")
assert all(k.isalpha() for k in M);(HERE/"numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k,v in M.items()));print(json.dumps(M,indent=0));print((HERE/"bodies.tex").read_text());print((HERE/"forecast.tex").read_text())
