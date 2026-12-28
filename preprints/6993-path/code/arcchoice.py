"""Paired track rankings, whole-date resampling and translated positive and negative controls."""

from arcmeasure import *
from dataclasses import dataclass


def group(t, extra=False):
    yield "all", np.ones(len(t), bool)
    if not extra:
        return
    for k in sorted(t.night.str[:7].unique()):
        yield k, t.night.str.startswith(k).values
    if t.source.nunique() == 1:
        for k in t.band.unique():
            yield k, t.band.values == k
    else:
        z = np.array([x if x.startswith("catalina") else "atlas" for x in t.source])
        for k in np.unique(z):
            yield k, z == k
        yield "no_lemmon", z != "catalina_lemmon"
    for k in [0, 1, 2, 3]:
        yield f"{k}m", t.kmlo.between(k * 1.0e6, (k + 1) * 1.0e6, inclusive="left").values
    for x, y in [(0.012, 0.032), (0.032, 0.055), (0.055, 0.085), (0.085, 0.112)]:
        yield f"b{x:.3f}", t.beta.between(x, y, inclusive="left").values


def cluster(g, delta, den, s0, s1, weight):
    days, i = np.unique(g.night.to_numpy(), return_inverse=True)
    a = np.array([np.bincount(i, weights=v) for v in [delta, den, s0, s1, weight]]).T
    return days, a


def cmp(g, w0, w1, rho, s0, s1, n=0, detail=False):
    # An equal-norm comparison. The rescaled difference has expectation
    # zero halfway between intersecting templates in the two-component mixture.
    p = 0.5 * (w0 + w1)
    delta = p * (s1 - s0)
    scale = p * (1.0 - rho) / (1.0 + rho) * (s1 + s0)
    q = p**2
    days, a = cluster(g, delta, scale, p * s0, p * s1, q)
    if detail:
        return pd.DataFrame(
            dict(night=days, D=a[:, 0], power=a[:, 1], h0=a[:, 2], h1=a[:, 3], weight=a[:, 4])
        )
    d, v, h0, h1, w = a.sum(0)
    r = dict(
        n=len(g),
        dates=len(a),
        cores=g.core.nunique(),
        S0=h0 / np.sqrt(w),
        S1=h1 / np.sqrt(w),
        D=d,
        scale=v,
        R=d / np.sqrt(2.0 * np.sum(q * (1.0 - rho))),
        positive=np.sum(a[:, 0] > 0.0),
        loeff=w * w / np.sum(a[:, 4] ** 2),
    )
    if n:
        rng = np.random.default_rng(20261227)
        B = rng.multinomial(len(a), np.full(len(a), 1.0 / len(a)), size=n) @ a
        r["Dlo"], r["Dhi"] = np.percentile(B[:, 0], [2.5, 97.5])
        r["minusmin"], r["minusmax"] = d - np.max(a[:, 0]), d - np.min(a[:, 0])
        r["weak"] = np.mean(B[:, 1] <= 0.0)
        if r["weak"] < 0.025 and v > 0.0:
            use = B[:, 1] > 0.0
            r["frac"] = 0.5 + 0.5 * d / v
            r["flo"], r["fhi"] = np.percentile(0.5 + 0.5 * B[use, 0] / B[use, 1], [2.5, 97.5])
    return r


def signal(g, w, s, n=0):
    days, i = np.unique(g.night.values, return_inverse=True)
    h = np.bincount(i, weights=w * s)
    m = np.bincount(i, weights=w * w)
    H = h.sum()
    M = m.sum()
    r = dict(
        n=len(g),
        dates=len(days),
        cores=g.core.nunique(),
        S=H / np.sqrt(M),
        amp=H / M,
        error=M ** (-0.5),
        positive=(h > 0.0).sum(),
        eff=M * M / (m @ m),
        kmmin=g.kmlo.min(),
        km=np.average(g.km, weights=w * w),
        beta=np.average(g.beta, weights=w * w),
    )
    if n:
        B = np.random.default_rng(20261227).multinomial(len(h), np.ones(len(h)) / len(h), size=n)
        r["lo"], r["hi"] = np.percentile((B @ h) / (B @ m), [2.5, 97.5])
        if len(h) > 1:
            u = (H - h) / (M - m)
            r.update(minusmin=u.min(), minusmax=u.max())
    return r


@dataclass
class Arc:
    src: str

    def __post_init__(self):
        meta = pd.read_csv("choice" + self.src + ".csv")
        table = pd.read_csv("paths" + self.src + ".csv")
        self.tbl = meta.join(table, on="row")
        with np.load("choice" + self.src + ".npz") as u:
            for k in u.files:
                setattr(self, k, u[k])
        assert np.isfinite(self.s + self.w + self.cover).all()

    def pairs(self):
        z = self.tbl
        profiles = []
        control = []
        nights = []
        for (case, off), g in z[z.beta < 0.112].groupby(["case", "off"]):
            base = case == "base" and off == 0.0
            for j, (A, B) in enumerate(pairs):
                a, b = indices[j]
                idx = g.index.values
                valid = (
                    (self.cover[idx, a] > 0.30)
                    & (self.cover[idx, b] > 0.30)
                    & (abs(self.rho[idx, j]) < 1.0 + 1.0e-6)
                )
                for region, m in group(g, base):
                    pick = idx[valid & m]
                    if len(pick) < 4:
                        continue
                    dat = z.iloc[pick]
                    c = np.clip(self.rho[pick, j], -1.0, 1.0)
                    sa = self.s[pick, a]
                    sb = self.s[pick, b]
                    W = (self.w[pick, a], self.w[pick, b], c)
                    p = dict(case=case, off=off, first=A, second=B, region=region)
                    if not off:
                        profiles.append(
                            dict(
                                **p,
                                **cmp(
                                    dat, *W, sa, sb, n=8000 if base and region == "all" else 2000
                                ),
                            )
                        )
                        if base and region == "all":
                            f = cmp(dat, *W, sa, sb, detail=True)
                            f["first"] = A
                            f["second"] = B
                            nights.append(f)
                    else:
                        for src, I, amp in [
                            ("sky", a, 0.0),
                            (A, a, 0.4),
                            (B, b, 0.4),
                            (A, a, 1.0),
                            (B, b, 1.0),
                        ]:
                            control.append(
                                dict(
                                    **p,
                                    inject=src,
                                    amp=amp,
                                    **cmp(
                                        dat,
                                        *W,
                                        sa + amp * self.b[pick, a, I],
                                        sb + amp * self.b[pick, b, I],
                                    ),
                                )
                            )
        return pd.DataFrame(profiles), pd.DataFrame(control), pd.concat(nights, ignore_index=True)

    def extent(self):
        z = self.tbl
        out = []
        for (case, off), g in z.groupby(["case", "off"]):
            idx = g.index.values
            for track in ["kick", "lag", "square", "charge", "fast", "forcing"]:
                j = names.index(track)
                ok = self.cover[idx, j] > 0.30
                groups = [
                    (str(k) + "m", (g.kmlo >= 1.0e6 * k) & (g.kmlo < 1.0e6 * (k + 1)))
                    for k in range(4)
                ]
                groups += [
                    ("main", g.beta < 0.112),
                    ("beyond", g.beta >= 0.112),
                    ("2to4", g.kmlo.between(2.0e6, 4.0e6, inclusive="left")),
                    ("b55-85", g.beta.between(0.055, 0.085, inclusive="left")),
                    ("b85-112", g.beta.between(0.085, 0.112, inclusive="left")),
                ]
                for region, m in groups:
                    pick = idx[ok & m.to_numpy()]
                    if len(pick) < 4:
                        continue
                    out.append(
                        dict(
                            case=case,
                            off=off,
                            model=track,
                            region=region,
                            **signal(
                                z.iloc[pick], self.w[pick, j], self.s[pick, j], n=0 if off else 5000
                            ),
                        )
                    )
        return pd.DataFrame(out)


def save(src):
    d = Arc(src)
    a, b, n = d.pairs()
    e = d.extent()
    key = "choice" + src
    for label, q in [("paired", a), ("inject", b), ("days", n), ("flux", e)]:
        q.to_csv(key + label + ".csv", index=False)
    r = a[(a.region == "all") & (a.case == "base")].copy()
    print(
        r[
            [
                "first",
                "second",
                "dates",
                "positive",
                "S0",
                "S1",
                "D",
                "Dlo",
                "Dhi",
                "R",
                "weak",
                "frac",
                "flo",
                "fhi",
            ]
        ]
        .round(2)
        .to_string(index=False),
        flush=True,
    )
    f = e[(e.off == 0) & (e.case == "base")]
    print(f.pivot(index="region", columns="model", values="S").round(2).to_string())
    return d


if __name__ == "__main__":
    for src in sys.argv[1:]:
        save(src)
