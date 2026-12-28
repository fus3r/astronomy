"""Reconcile the direct five-epoch search with the search seeded from four epochs."""

from twinfive import *


def run(k):
    z = pd.read_csv(base / (k + "-independent.csv"))
    r = (z.swap & 8) > 0
    z.loc[r, "swap"] = z.loc[r, "swap"] ^ 7
    z.loc[r, ["ax", "ay", "az", "bx", "by", "bz"]] *= -1.0
    z["seed"] = -1.0
    v = pd.read_csv(base / (k + "-visits.csv"))
    w = pd.read_csv(base / (k + "-fit.csv"))
    a = pd.concat([z, w], ignore_index=True)
    name = k + "-combined"
    a.to_csv(base / (name + "-fit.csv"), index=False)
    v.to_csv(base / (name + "-visits.csv"), index=False)
    report(name)


if __name__ == "__main__":
    run(sys.argv[1])
