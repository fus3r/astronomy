"""Every number quoted in the paper, from the tables in data/. Writes numbers.tex and the two paper tables."""
import json,os,sys
from pathlib import Path
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent;DATA=Path(os.environ.get("IMPOSTORS_DATA",HERE/"data"));OUT=Path(os.environ.get("IMPOSTORS_OUT",HERE))
N={}
def put(k,v):N[k]=v;return v
def wilson(k,n):
    z=1.96;p=k/n;d=1+z*z/n;c=(p+z*z/2/n)/d;h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/d;return c-h,c+h
def auc(s,y):
    a,b=s[y],s[~y];return float(np.mean([(np.sum(x>b)+.5*np.sum(x==b))/len(b) for x in a]))
def load():
    d=pd.read_csv(DATA/"labels.csv",low_memory=False)
    for c in ("fresh","wide","covered","strict_sample","gold_sample"):d[c]=d[c].isin([True,"True"])
    d["pair"]=d.verdict.eq("twin");d["clear"]=d.verdict.astype(str).str.startswith("cleared");d["sb2"]=d.comments.eq("SB2");d["planet"]=d.known_system.notna()&~d.sb2
    d["rvpair"]=d.rv_verdict.eq("twin");d["rvclear"]=d.rv_verdict.eq("cleared");return d
def excess(d):
    # Magnitudes above single dwarfs of the same color. An equal pair should give 0.75.
    M=(d.phot_g_mean_mag+5*np.log10(d.parallax/100.)).to_numpy();c=d.bp_rp.to_numpy();ref=np.flatnonzero((d.clear|d.planet).to_numpy());o=np.full(len(d),np.nan)
    for i in range(len(d)):
        a=abs(c[ref]-c[i]);a[ref==i]=9.;k=np.argsort(a)[:21];k=k[a[k]<.35]
        if len(k)<8:continue
        x=c[ref][k]-c[i];y=M[ref][k];u=y-np.polyval(np.polyfit(x,y,1),x);g=abs(u)<2.5*1.4826*np.median(abs(u))+.05;o[i]=np.polyfit(x[g],y[g],1)[1]-M[i]
    return pd.Series(o,d.index)
def pooled(x,col="rv_doppler",err="rv_e_doppler",floor=.1):
    w=1/(x[err]**2+floor**2);return float((w*x[col]).sum()/w.sum()),float(w.sum()**-.5)
def run(show=True):
    d=load();k=pd.read_csv(DATA/"keck.csv",index_col=0);n=pd.read_csv(DATA/"null.csv.gz");s=pd.read_csv(DATA/"scrambled.csv.gz")
    # Keck: blind score, then the later labels on the same stars
    h=k[k.held_out];y=h.keck.eq("double");a=h.blind_score.to_numpy();put("blindRight",int(round(auc(a,y.to_numpy())*y.sum()*(~y).sum())));put("blindAll",int(y.sum()*(~y).sum()))
    put("sizeRight",int(round((1-auc(h.two.to_numpy(),y.to_numpy()))*y.sum()*(~y).sum())))
    for a in ("double","single"):
        q=k[(k.keck==a)&(k["sample"]=="cool")];put("keck"+a.title(),len(q))
        for v in ("twin","suspect","undecided"):put("keck"+a.title()+v.title(),int(q.verdict.eq(v).sum()))
        put("keck"+a.title()+"Cleared",int(q.verdict.astype(str).str.startswith("cleared").sum()))
    q=k[(k.keck=="single")&(k["sample"]=="hot")];put("hotSingle",len(q));put("hotSinglePair",int(q.verdict.eq("twin").sum()));put("hotSingleClear",int(q.verdict.astype(str).str.startswith("cleared").sum()))
    # survey
    put("stars",len(d));put("imaged",int((d.verdict!="unmeasured").sum()));put("covered",int(d.covered.sum()))
    put("imgPair",int(d.pair.sum()));put("imgClear",int(d.clear.sum()));put("imgOther",int(d.verdict.isin(["other"]).sum()));put("imgSuspect",int(d.verdict.eq("suspect").sum()))
    e=d.evidence;put("pairBoth",int(e.eq("pair, both").sum()));put("pairImages",int(e.eq("pair, images").sum()));put("pairSpectra",int(e.eq("pair, spectra").sum()));put("provisional",int(e.eq("pair, provisional").sum()));put("conflict",int(e.eq("conflict").sum()))
    put("clearBoth",int(e.eq("cleared, both").sum()));put("clearImages",int(e.eq("cleared, images").sum()));put("clearSpectra",int(e.eq("cleared, spectra").sum()))
    put("pairs",N["pairBoth"]+N["pairImages"]+N["pairSpectra"]);put("cleared",N["clearBoth"]+N["clearImages"]+N["clearSpectra"]);put("decided",N["pairs"]+N["cleared"]);put("undecided",len(d)-N["decided"]-N["provisional"]-N["conflict"])
    put("clearNew",int((e.str.startswith("cleared")&~d.planet).sum()));put("clearKnown",int((e.str.startswith("cleared")&d.planet).sum()))
    # known answers, stars never seen before the rule was fixed
    f=d[d.fresh&d.covered&(d.planet|d.sb2)];put("knownPlanets",int(f.planet.sum()));put("knownPlanetsClear",int((f.planet&f.clear).sum()));put("knownPlanetsPair",int((f.planet&f.pair).sum()));put("knownDoubles",int(f.sb2.sum()));put("knownDoublesPair",int((f.sb2&f.pair).sum()));put("knownDoublesClear",int((f.sb2&f.clear).sum()))
    if f.sb2.any() and f.planet.any():put("knownAuc",round(auc((f.gain/np.maximum(f.se,.1)).to_numpy(),f.sb2.to_numpy()),3))
    g=d[d.planet];put("planetsAnyClear",int(g.evidence.str.startswith("cleared").sum()));put("planetsAny",len(g));put("planetsAnyPair",int(g.evidence.str.startswith("pair").sum()))
    # the Gaia team's own spectra (Table A.1 of the catalogue paper), never used to set a rule
    v=d[d.gaia_followup.eq("Validated")];w=d[d.gaia_followup.eq("SB2")];x=d[d.gaia_followup.eq("Single")]
    for lab,q in (("followPlanets",v),("followDoubles",w),("followSingles",x)):
        put(lab,len(q));put(lab+"Clear",int(q.evidence.str.startswith("cleared").sum()));put(lab+"Pair",int(q.evidence.isin(["pair, both","pair, images","pair, spectra","pair, provisional"]).sum()))
    put("knownPlanetsShare",round(100*N["knownPlanetsClear"]/max(1,N["knownPlanets"])))
    x=d[e.eq("conflict")].iloc[0];put("conflictGain",f"{x.gain:.2f}");put("conflictErr",f"{x.se:.2f}");put("conflictRv",f"{x.rv_best:.2f}".replace("-","$-$"));put("conflictRvErr",f"{x.rv_e_best:.2f}");put("conflictNames",", ".join(d[e.eq("conflict")].key.str.replace("Gaia-ASOI-","")))
    put("wobbleTwentieth",int((d.wobble<=.05).sum()));put("wobbleMedian",round(float(d.wobble.median()),3))
    # wrong orbits
    put("nullPairings",len(n));c=n[n.covered];put("nullTwin",int(c.verdict.eq("twin").sum()));put("nullNamed",int(c.named.sum()));put("nullRate",round(100*c.verdict.eq("twin").mean(),2));put("nullNamedRate",round(100*c.named.mean(),2))
    q=s[~s.own.isin(["twin","other","suspect"])];put("scrOrbits",len(q));put("scrTwinRate",round(100*q.verdict.eq("twin").mean(),2));put("scrNamedRate",round(100*q.named.mean(),2))
    b=[0,12,13,14,30];r=q.groupby(pd.cut(q.G,b),observed=True).named.mean();D=d[d.population.eq("D")&d.covered];m=D.groupby(pd.cut(D.phot_g_mean_mag,b),observed=True).size();put("falseNamedD",round(float((r*m).sum()),1));g=d[d.gold_sample&d.covered].groupby(pd.cut(d[d.gold_sample&d.covered].phot_g_mean_mag,b),observed=True).size();put("falseNamedGold",round(float((r*g).sum()),1));A=d[d.covered];put("falseNamedAll",round(float((r*A.groupby(pd.cut(A.phot_g_mean_mag,b),observed=True).size()).sum()),1))
    # A real pair on a correct orbit cannot give a negative gain, so wrong-sign signals count the false ones.
    m=A[(A.gain<-.4)&(A.z<-3)];put("negTwin",len(m));put("negNamed",int(((m.g_one.isna()|(m.g_one<-.4))&(m.g_two.isna()|(m.g_two<-.4))&(m.z_extended<-3)).sum()))
    put("injected",int(d.inj_n.sum()));put("injectedClear",int(d.inj_clear.sum()));put("injectedClearRate",round(100*d.inj_clear.sum()/max(1,d.inj_n.sum()),1))
    # images against spectra
    z=d[d.rv_verdict.isin(["twin","cleared","undecided"])];put("spectraStars",len(z));t=d[(d.pair|d.clear)&(d.rvpair|d.rvclear)];put("bothDecide",len(t));put("bothAgree",int(((t.pair&t.rvpair)|(t.clear&t.rvclear)).sum()));put("bothPair",int((t.pair&t.rvpair).sum()));put("bothClear",int((t.clear&t.rvclear).sum()))
    for lab,x in (("Pair",z[z.pair]),("Clear",z[z.clear]),("PairFaint",z[z.pair&z.rv_verdict.eq("undecided")]),("ClearFaint",z[z.clear&z.rv_verdict.eq("undecided")])):
        put("dop"+lab+"N",len(x))
        if len(x):u=pooled(x);put("dop"+lab,round(u[0],2));put("dop"+lab+"Err",round(u[1],2))
    t=pd.read_csv(DATA/"twin-share.csv").set_index("group")
    for lab,g in (("Named","named"),("Prov","provisional"),("Dark","named, dark table")):
        x=t.loc[g];put("share"+lab,round(100*x.mid));put("share"+lab+"Lo",round(100*x.lo95));put("share"+lab+"Hi",round(100*x.hi95));put("share"+lab+"N",int(x.n));put("share"+lab+"Mean",f"{x['mean']:.2f}");put("share"+lab+"Err",f"{x.se:.2f}");put("share"+lab+"Pair",f"{x.pair:.2f}")
    x=excess(d);put("brightPair",f"{x[e.isin(['pair, both','pair, images'])].median():.2f}");put("brightDouble",f"{x[d.sb2].median():.2f}");put("brightDoubleN",int(x[d.sb2].notna().sum()))
    put("bothDecidePair",int((d.pair&(d.rvpair|d.rvclear)).sum()));put("wideGoldN",int((d.wide&d.gold_sample).sum()));put("wideGoldPair",int((d.wide&d.gold_sample&d.pair).sum()));put("allDoubles",int(d.sb2.sum()));put("allDoublesClear",int((d.sb2&e.str.startswith("cleared")).sum()));put("allDoublesPair",int((d.sb2&e.str.startswith("pair")).sum()))
    # published pair catalogue
    for v in ("pair","near_floor","no pair found"):
        x=d[d.m_state.eq(v)];w=v.title().replace("_","").replace(" ","");put("mar"+w,len(x));put("mar"+w+"Pair",int(x.pair.sum()));put("mar"+w+"Clear",int(x.clear.sum()))
    put("pairsNotInMar",int((e.str.startswith("pair")&~d.m_state.isin(["pair","near_floor"])).sum()))
    # fractions
    fr=[]
    def frac(x,lab):
        if len(x)==0:return
        a,c=int(x.pair.sum()),int(x.clear.sum());l=wilson(a,len(x));fr.append(dict(group=lab,n=len(x),pair=a,cleared=c,share=a/len(x),lo=l[0],hi=l[1],upper=1-c/len(x)))
    W=d[d.wide];frac(W,"wide, all")
    for lab,x in (("wide, BP-RP > 1.8",W[W.bp_rp>1.8]),("wide, BP-RP < 1.8",W[W.bp_rp<=1.8])):frac(x,lab)
    for lo,hi in ((-.01,.1),(.1,.5),(.5,.9),(.9,.99),(.99,1.)):frac(W[(W.p_dark>lo)&(W.p_dark<=hi)],f"wide, p_dark {max(lo,0):g}-{hi:g}")
    for lab,x in (("wide, strict",W[W.strict_sample]),("wide, gold",W[W.gold_sample]),("covered D, gold",D[D.gold_sample]),("covered D, strict not gold",D[D.strict_sample&~D.gold_sample])):frac(x,lab)
    fr=pd.DataFrame(fr);x=fr.set_index("group")
    for key,lab in (("wideAll","wide, all"),("wideRed","wide, BP-RP > 1.8"),("wideBlue","wide, BP-RP < 1.8"),("goldD","covered D, gold")):
        if lab in x.index:put(key+"N",int(x.n[lab]));put(key+"Pair",int(x.pair[lab]));put(key+"Clear",int(x.cleared[lab]));put(key+"Share",round(100*x.share[lab]));put(key+"Lo",round(100*x.lo[lab]));put(key+"Hi",round(100*x.hi[lab]))
    P=d[d.population.eq("D")&e.str.startswith("pair")];put("pairsD",int((P.evidence!="pair, provisional").sum()));put("pairsDProv",int((P.evidence=="pair, provisional").sum()));put("coveredD",len(D));put("clearD",int(D.evidence.str.startswith("cleared").sum()));put("goldPairs",int((d.gold_sample&e.isin(["pair, both","pair, images","pair, spectra"])).sum()));put("goldProv",int((d.gold_sample&e.eq("pair, provisional")).sum()));put("goldClear",int((d.gold_sample&e.str.startswith("cleared")).sum()));put("goldStars",int(d.gold_sample.sum()))
    assert N["knownPlanetsPair"]==N["knownDoublesClear"]==N["followPlanetsPair"]==N["followDoublesClear"]==0,"the paper says none"
    put("strictPairs",int((d.strict_sample&e.isin(["pair, both","pair, images","pair, spectra"])).sum()))
    if show:
        print(json.dumps(N,indent=0).replace("\n"," "));print(fr.round(3).to_string(index=False));print(pd.crosstab(d.population,d.evidence,margins=True).to_string())
    return d,k,fr
def counts(d):
    # Final labels by group.
    g=[("Published table of dark companions",["D"]),("Large orbit on the sky",["W"]),("Good match in color and brightness",["H"]),("Known systems and others",["K","M"]),("All",list("DWHKM"))];r=[]
    for lab,k in g:
        e=d[d.population.isin(k)].evidence;a=e.isin(["pair, both","pair, images","pair, spectra"]).sum();b=e.eq("pair, provisional").sum();c=e.str.startswith("cleared").sum();x=e.eq("conflict").sum();n=len(e)
        r.append(" & ".join([lab]+[f"{v:,}".replace(",","{,}") for v in (n,a,b,c,x,n-a-b-c-x)])+" "+chr(92)*2)
    r.insert(4,r"\midrule");(OUT/"counts.tex").write_text("% Written by summary.py. Do not edit.\n"+"\n".join(r)+"\n")
def pairs(d):
    # Named pairs that the published table lists as dark companions.
    q=d[d.population.eq("D")&d.evidence.isin(["pair, both","pair, images","pair, spectra"])].sort_values("p_dark",ascending=False);r=[]
    num=lambda v,e:f"${v:.2f}\\pm{e:.2f}$" if np.isfinite(v) and np.isfinite(e) else "--"
    for x in q.itertuples():
        r.append(" & ".join([x.key.replace("Gaia-ASOI-",""),str(x.source_id),f"{x.phot_g_mean_mag:.1f}",f"{x.period:.0f}",f"{x.m2_dark:.1f}",f"{x.p_dark:.2f}",num(x.gain,x.se),num(x.rv_doppler,x.rv_e_doppler)])+" "+chr(92)*2)
    (OUT/"pairs.tex").write_text("% Written by summary.py. Do not edit.\n"+"\n".join(r)+"\n")
    return q
def tex(d):
    w=["Zero","One","Two","Three","Four","Five","Six","Seven","Eight","Nine"];name=lambda k:"".join(w[int(c)] if c.isdigit() else c for c in k)
    f=lambda v:f"{v:,}".replace(",","{,}") if isinstance(v,(int,np.integer)) and abs(v)>9999 else (f"{v:,}".replace(",","{,}") if isinstance(v,(int,np.integer)) else str(v))
    (OUT/"numbers.tex").write_text("% Written by summary.py. Do not edit.\n"+"".join(f"\\newcommand{{\\n{name(k)[0].upper()+name(k)[1:]}}}{{{f(v)}}}\n" for k,v in N.items()))
if __name__=="__main__":
    d,k,fr=run();tex(d);pairs(d);counts(d);fr.round(4).to_csv(DATA/"fractions.csv",index=False)
