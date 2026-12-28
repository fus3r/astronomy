"""Cross-visit F350LP checks for resolved and unresolved pairs."""

from twingroup import *
from twincal import ref


def widefit(visit, profile):
    # Choose the brightest two recurrent peaks in registered data.
    q = pd.read_csv(base / "literature.csv")
    tags = ranked(q[q.visit == visit])
    rows, pics, stack = align(tags)
    v = ndi.gaussian_filter(stack, 0.64)
    j, i = np.indices(v.shape) - v.shape[0] // 2
    indices = np.where((v == ndi.maximum_filter(v, size=5)) & (i * i + j * j < 32**2))
    k = np.argsort(-v[indices])[:3]
    coords = np.array([i[indices][k], j[indices][k]]).T
    values = v[indices][k]
    print(visit, "peaks", coords.tolist(), np.round(values, 1), flush=True)
    a, b = coords[:2]
    w = np.clip(values[1] / values[0], 0.25, 0.98)
    origin = (a + w * b) / (1 + w)
    data = getvisit(tags, xy=origin)
    vec = data[0].mat @ (b - a)
    radius = min(8.9, np.hypot(*(b - a)) * 0.5 + 4.0)
    g = Group(data, profile, radius=radius)
    trial = g.solve(np.r_[g.start, vec / 40.0, w], None, maxstep=15.0)
    v = trial.x[g.N : g.N + 2] * 40.0
    c = np.linalg.pinv(trial.jac.T @ trial.jac)[g.N : g.N + 2, g.N : g.N + 2] * 1600.0
    return dict(
        hyp="free",
        e=v[0],
        nort=v[1],
        sep=np.linalg.norm(v),
        pa=np.degrees(np.arctan2(*v)) % 360.0,
        ratio=trial.x[-1],
        cost=2.0 * trial.cost / len(trial.fun),
        se=np.sqrt(c[0, 0]),
        sn=np.sqrt(c[1, 1]),
        en=c[1, 0],
    )


def run(profile):
    out = []
    for visit, e, n, se, sn in ref:
        q = pd.read_csv(base / "literature.csv")
        if not all(location(tag).exists() for tag in q[q.visit == visit].obs_id):
            continue
        if visit in ["iffc07", "iffc01", "iffc02"]:
            v = widefit(visit, profile)
        else:
            p = base / (visit + "-" + profile + "-groups.csv")
            if not p.exists():
                analyze(visit, profile)
            r = pd.read_csv(p)
            v = r[r.hyp == ("0.8" if visit == "iffc08" else "free")].iloc[0].to_dict()
        flip = v["e"] * e + v["nort"] * n < 0.0
        de = v["e"] * (-1.0 if flip else 1.0) - e
        dn = v["nort"] * (-1.0 if flip else 1.0) - n
        dr = v["sep"] - np.hypot(e, n)
        da = (v["pa"] - np.degrees(np.arctan2(e, n)) + 90.0) % 180.0 - 90.0
        keep = (
            (abs(dr) <= 10 and abs(da) <= 15.0)
            if visit == "iffc08"
            else (max(abs(de), abs(dn)) <= 5.0)
        )
        out.append(
            dict(
                visit=visit,
                lit_e=e,
                lit_n=n,
                lit_se=se,
                lit_sn=sn,
                flip=flip,
                de=de,
                dn=dn,
                dr=dr,
                da=da,
                passed=keep,
                **v,
            )
        )
    a = pd.DataFrame(out)
    a.to_csv(base / (profile + "-litcheck.csv"), index=False)
    print(
        a[
            [
                "visit",
                "lit_e",
                "lit_n",
                "e",
                "nort",
                "de",
                "dn",
                "dr",
                "da",
                "flip",
                "ratio",
                "cost",
                "passed",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    for key in sys.argv[1:]:
        run(key)
