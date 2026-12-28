"""Changes within each visit, detector placement checks and influence of the PSF model."""

import numpy as np, pandas as pd, sys
from twingroup import *
from twinorbit import group, ephem, inputs
import twinwide as wide

STUDY = ["if8h04", "ifm601", "ifm603", "ifm604"]


def widevisit(visit, xy):
    q = choose("end" if visit == "ifm605" else "wide")
    data = []
    for tag in ranked(q[q.visit == visit]):
        m, z, q, r = wide.get(tag)
        data.append(centered(tag, m, z, q, r, m["x"] + xy[0], m["y"] + xy[1]))
    return data


def solveclose(ds, profile, vec, ratio, **opts):
    g = Group(ds, profile, **opts)
    x = g.solve(np.r_[g.start, vec / 40.0, ratio], ratio=None, maxstep=5.0)
    f = x.x[: g.N].reshape(len(ds), g.width).T
    # Conditional uncertainty, keeping the response basis fixed.
    d = np.linalg.pinv(x.jac.T @ x.jac)[g.N : g.N + 2, g.N : g.N + 2] * 1600.0
    z = x.x[g.N : g.N + 2] * 40.0
    return dict(
        nobs=len(ds),
        e=z[0],
        n=z[1],
        sep=np.linalg.norm(z),
        pa=np.degrees(np.arctan2(*z)) % 360.0,
        ratio=x.x[-1],
        see=np.sqrt(d[0, 0]),
        snn=np.sqrt(d[1, 1]),
        en=d[1, 0],
        astig=0.0 if g.width == 5 else f[5].mean(),
        focus=f[4].mean(),
        cost=2.0 * x.cost / len(x.fun),
        x=f[0].mean(),
        y=f[1].mean(),
        rate=np.mean(np.exp(f[2]) * [w.flux / w.m["t"] for w in ds]),
        mjd=np.mean([w.m["mjd"] for w in ds]),
        status=x.status,
    )


def runs(visit, profile):
    data = dataset(visit)
    xy = [
        data[0].cx + data[0].x - data[0].m["x"],
        data[0].cy + data[0].y - data[0].m["y"],
    ]
    w = widevisit(visit, xy) if visit in STUDY[1:] else []
    v = pd.read_csv(base / (visit + "-" + profile + "-groups.csv"))
    origin = v[v.hyp == "free"].iloc[0]
    pos = np.array([origin.e, origin.nort])
    ratio = origin.ratio
    whole = data + w
    for part, ds in [
        ("main", data),
        ("first", data[:3]),
        ("last", data[3:]),
        ("wide", w),
        ("joint", whole),
        *[(r.id, [r]) for r in whole],
    ]:
        if not len(ds):
            continue
        row = solveclose(ds, profile, pos, ratio)
        yield dict(visit=visit, part=part, variant="sun", **row)
    for var, opts in [
        ("red", {"color": 1.5}),
        ("blue", {"color": 0.0}),
        ("narrow", {"radius": 4.5}),
        ("outer", {"radius": 7.2}),
        ("noise", {"sysfrac": 0.0}),
        ("loose", {"sysfrac": 0.060}),
    ]:
        yield dict(
            visit=visit,
            part="main",
            variant=var,
            **solveclose(data, profile, pos, ratio, **opts),
        )


def run(profile, targets):
    out = []
    for key in targets:
        out.extend(runs(key, profile))
    t = pd.DataFrame(out)
    t.to_csv(base / (profile + "-time.csv"), index=False)
    print(
        t[(t.variant == "sun") & t.part.isin(["main", "first", "last", "wide"])][
            ["visit", "part", "e", "n", "ratio", "focus", "astig", "cost", "see", "snn"]
        ]
        .round(3)
        .to_string(index=False),
        flush=True,
    )
    if set(STUDY) <= set(targets):
        v = t[t.part.str.len() == 9].rename(columns={"part": "obs_id"})
        o = v[v.visit.isin(STUDY)].merge(
            ephem().drop(columns=["mjd", "visit"]), on="obs_id", validate="1:1"
        )
        o.to_csv(base / (profile + "-by-frame.csv"), index=False)
        for part in ["main", "joint"]:
            r = t[
                (t.variant == "sun") & (t.part == part) & t.visit.isin(STUDY)
            ].set_index("visit")
            tmp = o if part == "joint" else o[o.obs_id.isin(choose("all").obs_id)]
            x = group(tmp)
            for k in ["e", "n"]:
                x[k] = x.visit.map(r[k])
            key = profile + "-" + part
            x.to_csv(base / (key + "-visits.csv"), index=False)
            inputs(x, base / (key + "-inputs.txt"))


if __name__ == "__main__":
    run(
        sys.argv[1], sys.argv[2:] if len(sys.argv) > 2 else STUDY + ["iez905", "iez906"]
    )
