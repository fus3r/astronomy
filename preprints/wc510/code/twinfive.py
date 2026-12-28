"""Re-evaluate relative orbit aliases with the fifth Hubble date."""

from twincross import *


def five(label, e=1.5, s=5.0):
    d = pd.read_csv(base / (label + "-main-visits.csv"))
    m = ephem()
    t = m[m.obs_id.isin(pd.read_csv(base / "reveal-files.csv").obs_id)]
    assert len(t) == 6
    row = t[["mjd", "tdb", "ra", "dec", "kmmas"]].mean().to_dict()
    a = pd.read_csv(base / ("reveal-" + label + ".csv"))
    u = a[(a.part == "whole") & (a.hyp == "0.8")].iloc[0]
    row.update(visit="ifm605", e=u.e, n=u.nort)
    z = pd.concat([d, pd.DataFrame([row])], ignore_index=True)
    z["sigma"] = [e, e, e, e, s]
    return z


def writeinputs(d, path):
    z = np.column_stack(
        ((d.tdb - T0) / BASE, d[["e", "n"]], projection(d).reshape(-1, 6))
    )
    z[:, 1:] /= d.sigma.to_numpy()[:, None]
    np.savetxt(path, z, fmt="%.16g", header=str(len(d)), comments="")


def run(label, out, src, err=1.5, err5=5.0):
    d = five(label, float(err), float(err5))
    d.to_csv(base / (out + "-visits.csv"), index=False)
    writeinputs(d, base / (out + "-inputs.txt"))
    z = pd.read_csv(base / (src + ".csv"))
    z = z.sort_values("loss")
    keys = ["swap", "circ", "freq", "ecc", "mean", "ax", "ay", "az", "bx", "by", "bz"]
    # Preserve the whole set of starting orbits, with local repeats.
    np.savetxt(
        base / (out + "-start.txt"),
        np.column_stack([z.index, z[keys]]),
        fmt=["%d"] * 3 + ["%.16g"] * 9,
    )
    subprocess.run(
        [
            base / "checked/add",
            base / (out + "-inputs.txt"),
            base / (out + "-start.txt"),
            base / (out + "-fit.csv"),
        ],
        check=True,
    )
    report(out)


def orient(q, d):
    y = d[["e", "n"]].to_numpy()
    a = np.where(
        q.swap.to_numpy()[:, None] & np.array([1, 2, 4, 0, 8])[None, :], -1.0, 1.0
    )
    return y[None] * a[:, :, None]


def report(out):
    z = geom(pd.read_csv(base / (out + "-fit.csv")))
    d = pd.read_csv(base / (out + "-visits.csv"))
    v = orient(z, d)
    f = calculate(z, d)
    err = (v - f) / d.sigma.to_numpy()[None, :, None]
    loss = np.sum(err**2, axis=(1, 2))
    print("loss check", np.max(abs(loss - z.loss)), flush=True)
    assert np.max(abs(loss - z.loss)) < 1e-5
    k = (z.rp >= 170.0) & (z.mass >= 1.12) & (z.mass <= 15.68)
    w = forecast(unique(z[k]))
    v = calculate(w, d)
    w["e5fit"] = v[:, 4, 0]
    w["n5fit"] = v[:, 4, 1]
    h = ephem()
    occ = h[h.visit == "2018"]
    xy = calculate(w, occ)
    for i, tag in enumerate(["begin", "noon", "end"]):
        w["e18" + tag] = xy[:, i, 0]
        w["n18" + tag] = xy[:, i, 1]
    w.to_csv(base / (out + "-groups.csv"), index=False)
    cols = [
        "swap",
        "circ",
        "loss",
        "period",
        "ecc",
        "a",
        "mass",
        "rho",
        "i18",
        "sep18",
        "pa18",
        "e5fit",
        "n5fit",
    ]
    print(
        w.groupby("swap", as_index=False).first()[cols].round(3).to_string(index=False)
    )
    print("bright to faint, either sign on final date", flush=True)
    print(w[(w.swap % 8) == 0][cols].head(6).round(3).to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "report":
        report(sys.argv[2])
    else:
        run(*sys.argv[1:])
