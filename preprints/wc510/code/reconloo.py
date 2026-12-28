"""What remains of the three-corner fit when one station is omitted?"""

from reconis import *


def loo():
    ref = pd.read_csv(root / "evidence-circle.csv")
    ref = ref[ref["mode"] == "free"].set_index("model")
    logs = []
    for site in load().site.unique():
        key = "no" + site
        if not (root / f"evidence-{key}.csv").exists():
            run(key, 4096, 12, 2)
            calc(key, 24)
        raw = pd.read_csv(root / f"evidence-{key}.csv")
        q = raw[raw["mode"] == "free"].set_index("model")
        s = pd.read_csv(root / f"weights-{key}.csv")
        for code in orders:
            r = s[s.model == code]
            logs.append(
                dict(
                    omitted=site,
                    model=code,
                    logz=q.loc[code, "logz"],
                    se=q.loc[code, "se"],
                    ess=q.loc[code, "ess"],
                    delta=ref.loc[code, "logz"] - q.loc[code, "logz"],
                    sep=r.sep.mean(),
                    pa=r.pa.mean(),
                    stars=r.sepStar.mean(),
                    fp=r.fp.mean(),
                )
            )
    t = pd.DataFrame(logs)
    t.to_csv(root / "omissions.csv", index=False)
    m = t.pivot(index="omitted", columns="model", values="logz")
    print(m.assign(diff=m.T5 - m.M5).round(3).to_string())
    print(t.nsmallest(6, "ess").round(3).to_string(index=False))


if __name__ == "__main__":
    loo()
