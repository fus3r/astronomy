"""Report orbit ambiguities and predictions without opening later images."""

import numpy as np, pandas as pd, sys
from scipy.special import logsumexp
from pathlib import Path

out = Path("recon")


def ranges(d):
    return {"central": d.mean(), "low": d.min(), "high": d.max()}


def sensitivity(m):
    def one(name, g, scatter):
        a = g.logw - g.delta * scatter
        p = np.exp(a - logsumexp(a))
        j = g.mean_period
        return dict(
            logsum=logsumexp(a),
            near13=p[j.between(12.75, 12.85)].sum(),
            near6=p[j.between(6.39, 6.40)].sum(),
            stable=p[g.delta == 0].sum(),
            one_change=p[(g.swap % 8) == 1].sum(),
            short_star=p[g.model.isin(["T5", "T3"])].sum(),
            T5=p[g.model == "T5"].sum(),
            T3=p[g.model == "T3"].sum(),
            first_T5=p[(g.model == "T5") & (g["rank"] == 0)].sum(),
            first_T3=p[(g.model == "T3") & (g["rank"] == 0)].sum(),
            first_M5=p[(g.model == "M5") & (g["rank"] == 0)].sum(),
            tail=p[g.cut > 20.0].sum(),
            weak=p[g.ess < 100.0].sum(),
            pmax=np.max(p * g.maxweight),
        )

    out = []
    for (prior, rep), g in m.groupby(["prior", "rep"]):
        for name, value in [
            ("any", 0.0),
            ("0.30", 1.0 / 0.30**2),
            ("0.20", 1.0 / 0.2**2),
            ("0.15", 1.0 / 0.15**2),
            ("0.10", 1.0 / 0.1**2),
            ("0.05", 1.0 / 0.05**2),
        ]:
            out.append(dict(prior=prior, rep=rep, scatter=name, **one(name, g, value)))
    frame = pd.DataFrame(out)
    result = []
    for (pr, sc), g in frame.groupby(["prior", "scatter"], sort=False):
        a = dict(prior=pr, scatter=sc)
        for k in g.columns[3:]:
            a[k] = g[k].mean()
            a[k + "_span"] = g[k].max() - g[k].min()
        result.append(a)
    return pd.DataFrame(result)


def aggregate(prefix="modes"):
    mass = pd.concat(
        [pd.read_csv(out / f"{prefix}-mass-{i}.csv") for i in range(4)],
        ignore_index=True,
    )
    stats = pd.concat(
        [pd.read_csv(out / f"{prefix}-stats-{i}.csv") for i in range(4)],
        ignore_index=True,
    )
    assert (stats.groupby(["model", "prior"]).size() == 4).all()
    assert (mass.groupby(["model", "rank", "prior"]).size() == 4).all()
    a = sensitivity(mass)
    a.to_csv(out / f"{prefix}-sensitivity.csv", index=False)
    print(
        a[
            [
                "prior",
                "scatter",
                "near13",
                "near6",
                "short_star",
                "first_T5",
                "first_T3",
                "weak",
                "tail",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    z = stats.drop(columns="rep").groupby(["model", "prior"]).mean().reset_index()
    z.to_csv(out / f"{prefix}-parameters.csv", index=False)
    print(
        z[z.prior == "uniform"][
            [
                "model",
                "period",
                "ecc",
                "mass",
                "density",
                "fp",
                "sepStar",
                "paStar",
                "sep06",
                "pa06",
                "sep12",
                "pa12",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    rows = []
    for (model, rank, prior), g in mass.groupby(["model", "rank", "prior"]):
        s = dict(model=model, order=rank, prior=prior)
        for k in ["mean_period", "mean_e", "mean_mass", "delta", "swap", "cut"]:
            s[k] = g[k].mean()
        s.update(
            logintegral=logsumexp(g.logw) - np.log(4.0),
            sd=g.logw.std(),
            essMin=g.ess.min(),
            maxFraction=g.maxweight.max(),
        )
        rows.append(s)
    table = pd.DataFrame(rows)
    table.to_csv(out / f"{prefix}-integrals.csv", index=False)
    rec = []
    t = pd.read_csv(out / "reserved-time.csv")
    for visit in ["06", "12"]:
        v = t[t.visit == "ifm6" + visit].iloc[0]
        for k in ["T5", "T3", "M5", "M6", "P3", "T6"]:
            parent = z[(z.model == k) & (z.prior == "uniform")].iloc[0]
            m = table[
                (table.model == k) & (table.prior == "uniform") & (table.order == 0)
            ].iloc[0]
            row = dict(
                visit=v.visit,
                mjd=v.mjd,
                release_mjd=v.release_mjd,
                model=k,
                mask=int(m["swap"]),
                period=parent.period,
            )
            for name in ["east", "north", "sep", "pa"]:
                for tail in ["_025", "_lo", "", "_hi", "_975"]:
                    row[name + tail] = parent[name + visit + tail]
            rec.append(row)
    rp = pd.DataFrame(rec)
    rp.to_csv(out / "blind.csv", index=False)
    print(
        rp[rp.model.isin(["T5", "T3"])][
            [
                "visit",
                "mjd",
                "model",
                "sep_025",
                "sep",
                "sep_975",
                "pa_025",
                "pa",
                "pa_975",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    aggregate(*sys.argv[1:])
