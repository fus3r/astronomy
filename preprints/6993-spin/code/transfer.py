"""Apply the optical solutions and the independent MPC harmonic fits to TESS."""
import numpy as np
import pandas as pd
from aliases import SIGNS, T0
from predict import DATA
from tessblind import predictions, days, summary

def brightness(r, t, longitude):
    theta = 2*np.pi*(r.rate*(t-T0)-SIGNS[r.sense]*longitude)
    mag = sum(getattr(r,f"cos{h}")*np.cos(h*theta)+getattr(r,f"sin{h}")*np.sin(h*theta)
              for h in range(1,5))
    return np.power(10.,-.4*mag)-1

def replay():
    models = pd.read_csv("aliases.csv")
    contrasts = {}
    cols = ["retro","pro","rshift","pshift"]
    for path in sorted(DATA.glob("lc*.csv.gz")):
        d = pd.read_csv(path)
        key = path.name[2:-7]
        sector = key.split("_")[0]
        optical, geo = predictions(d.jd.to_numpy())
        np.testing.assert_allclose(optical,d[cols].values,rtol=0,atol=2e-7)
        np.testing.assert_allclose(geo.t,d.tdb_emit,rtol=0,atol=3e-9)
        def record(frame,label,loc):
            z = days(frame,key,loc)
            z["sector"] = sector
            contrasts.setdefault((label,loc),[]).append(z)
        for loc in "CEW":
            record(d,"optical",loc)
        longitude = np.arctan2(geo.y.to_numpy(),geo.x.to_numpy())/(2*np.pi)
        for name, fits in models.groupby("model",sort=False):
            frame = d.copy()
            for r in fits.itertuples():
                frame[r.sense] = brightness(r,geo.t.to_numpy(),longitude)
            record(frame,name,"C")
    results = []
    for (model,loc),ds in contrasts.items():
        allrows = pd.concat(ds,ignore_index=True)
        for sector in [*allrows.sector.unique(),"reserved"]:
            tag = (allrows.sector!="43") if sector=="reserved" else allrows.sector==sector
            item = summary(allrows[tag])
            if model!="optical":
                for col in ["shiftR","shiftP"]:
                    item.pop(col)
            results.append(dict(model=model,sector=sector,position=loc,**item))
    tab = pd.DataFrame(results)
    archived = pd.read_csv(DATA/"firstall.csv")
    pd.testing.assert_frame_equal(tab[tab.model=="optical"][archived.columns],archived,
                                  check_exact=False,atol=1.e-8,rtol=1.e-8)
    tab.to_csv("transfer.csv",index=False)
    print(tab[(tab.position=="C") & (tab.sector=="reserved")].round(5).to_string(index=False))

if __name__=="__main__":
    replay()
