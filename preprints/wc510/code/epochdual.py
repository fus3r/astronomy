"""Motion-robust lower bounds on the predicted stellar broadening.
The weights depend on the scan geometry alone. These are exploratory checks.
"""

from epochgeom import *

# Two wide sectors in Cartesian E,N coordinates. Axis means axis modulo 180 degrees.
sectors = {"long": (0.14, 0.50, 35.0), "cross": (-0.405, 0.05, 30.0)}
# Lower and upper multiplicative response. "motion" uses unknown relative proper
# motion and parallax. "curved" includes arbitrary constant relative acceleration.
models = {
    "motion": (False, 0.90, 1.15),
    "curved": (True, 0.90, 1.15),
    "wide": (False, 0.80, 1.25),
    "near": (False, 0.95, 1.08),
}


def system(case, dim):
    l, h, d = sectors[case]
    Q = np.zeros((dim, dim))
    Q[:2, :2] = [[-l * h, 0.5 * (l + h)], [0.5 * (l + h), -1.0]]
    P = np.zeros_like(Q)
    P[0, 0] = P[1, 1] = 1.0
    return P, Q


def gram(X, w, lo, hi):
    return X.T @ (np.minimum(w * lo, w * hi)[:, None] * X)


def solve(d, case, kind, robust=0.03):
    import cvxpy as cp

    acc, lo, hi = models[kind]
    X = geom(d, True, acc)
    n, m = X.shape
    P, Q = system(case, m)
    vp = cp.Variable(n, nonneg=True)
    vn = cp.Variable(n, nonneg=True)
    s = cp.Variable(nonneg=True)
    w = vp - vn
    g = X.T @ cp.diag(lo * vp - hi * vn) @ X
    req = [
        g - P - s * Q >> 1.0e-5 * np.eye(m),
        cp.sum(w) == 0.0,
        d.side.to_numpy() @ w == 0.0,
    ]
    prob = cp.Problem(cp.Minimize(cp.norm(w, 2) + robust * cp.sum(vp + vn)), req)
    try:
        prob.solve(
            solver="CLARABEL",
            tol_gap_abs=1.0e-8,
            tol_gap_rel=1.0e-8,
            tol_feas=1.0e-8,
            max_iter=150,
        )
    except cp.error.SolverError:
        return
    if w.value is None:
        return
    v = w.value
    t = s.value
    e = np.linalg.eigvalsh(gram(X, v, lo, hi) - P - t * Q)
    if e[0] <= 1.0e-6 or abs(v).max() > 1.0e3:
        return
    return v, t, e


def controls_geometry():
    # The catalog images of comparison stars supply scan times and angles. For
    # their geometry only, approximate Gaia's parallax factor with Earth's.
    table = pd.read_csv(D / "field-transits.csv")
    field = pd.read_csv(D / "matched.csv").set_index("source_id")
    a = field.loc[table.source_id]
    ra, dec = np.deg2rad(a.ra.to_numpy()), np.deg2rad(a.dec.to_numpy())
    tabtime = epoch(table.sec)
    theta = np.deg2rad(table.angle.to_numpy())
    x, y = np.sin(theta), np.cos(theta)
    al = np.stack(
        [
            -x * np.sin(ra) - y * np.cos(ra) * np.sin(dec),
            x * np.cos(ra) - y * np.sin(ra) * np.sin(dec),
            y * np.cos(dec),
        ],
        axis=0,
    )
    # Interpolate the Earth vector from a daily grid.
    from scipy.interpolate import CubicSpline

    t = np.arange(2014.0, 2021.0, 1.0 / 365.25)
    b = CubicSpline(
        t,
        get_body_barycentric("earth", Time(t, format="jyear", scale="tcb")).xyz.value,
        axis=1,
    )(tabtime)
    dp = np.sum(
        al * (get_body_barycentric("earth", when).xyz.value[:, None] - b), axis=0
    )
    table = table.assign(
        nx=x, ny=y, dt=tabtime - when.tcb.jyear, dp=dp, side=0.5 - table.fov % 2
    )
    return table


def assess(d, case, kind, z=None):
    if z is None:
        z = solve(d, case, kind)
    if z is None:
        return
    w, s, e = z
    a = d.res.to_numpy()
    day = pd.factorize(d.cluster)[0]
    value = w @ a
    u = np.bincount(day, weights=abs(w))
    # Nominal per-transit scale and an extreme case of full within-group dependence.
    S = 21.0 * np.linalg.norm(w)
    Sd = 21.0 * np.linalg.norm(u)
    out = dict(
        source_id=d.source_id.iloc[0],
        hypothesis=case,
        kind=kind,
        n=len(d),
        value=value,
        side=w @ d.side.to_numpy(),
        modifier=s,
        eigen=e[0],
        abs=abs(w).sum(),
        norm=np.linalg.norm(w),
        S=S,
        Sd=Sd,
        offset=value / S,
        offsetDay=value / Sd,
    )
    dmin = sectors[case][2]
    for f in [0.16, 0.21, 0.25]:
        k = str(round(100 * f))
        out["gap" + k] = f * dmin**2 - value
        out["need" + k] = (f * dmin**2 - value) / S
        out["day" + k] = (f * dmin**2 - value) / Sd
    return out


def one(data, tag, keys):
    q = []
    for j, (k, g) in enumerate(data.groupby("source_id")):
        for case in sectors:
            for kind in keys:
                z = assess(g, case, kind)
                if z:
                    q.append(z)
        if j % 20 == 0:
            print("contrasts", j, len(q), flush=True)
    t = pd.DataFrame(q)
    print(
        t.groupby(["hypothesis", "kind"])
        .offset.agg(["count", "min", "median", "max"])
        .round(2)
        .to_string()
    )
    t.to_csv(D / (tag + "-scores.csv"), index=False)
    return t


def target_data():
    d = geo()
    vals = []
    a = []
    for name in sectors:
        for kind in models:
            z = solve(d, name, kind)
            w, s, e = z
            q = assess(d, name, kind, z)
            vals.append(q)
            a.append(pd.DataFrame(dict(hypothesis=name, kind=kind, tid=d.tid, w=w)))
    pd.concat(a).to_csv(D / "weights.csv", index=False)
    v = pd.DataFrame(vals)
    v.to_csv(D / "object-scores.csv", index=False)
    print(
        v[
            [
                "hypothesis",
                "kind",
                "value",
                "abs",
                "norm",
                "S",
                "Sd",
                "gap16",
                "need16",
                "day16",
            ]
        ]
        .round(2)
        .to_string(index=False),
        flush=True,
    )


def benchmark():
    t = pd.read_csv(D / "object-scores.csv")
    controls = pd.read_csv(D / "control-scores.csv")
    r = []
    for u in t.itertuples(index=False):
        a = controls[(controls.hypothesis == u.hypothesis) & (controls.kind == u.kind)]
        if len(a) == 0:
            continue
        for z in [16, 21, 25]:
            req = getattr(u, "need" + str(z))
            day = getattr(u, "day" + str(z))
            r.append(
                dict(
                    hypothesis=u.hypothesis,
                    kind=u.kind,
                    q=z / 100.0,
                    n=len(a),
                    offset=-req,
                    small=(a.offset <= -req).sum(),
                    nday=(a.offsetDay <= -day).sum(),
                    p01=a.offset.quantile(0.01),
                    p05=a.offset.quantile(0.05),
                    median=a.offset.median(),
                    p95=a.offset.quantile(0.95),
                    p99=a.offset.quantile(0.99),
                    minimum=a.offset.min(),
                )
            )
    v = pd.DataFrame(r)
    v.to_csv(D / "benchmark.csv", index=False)
    print(v[v.q == 0.16].round(3).to_string(index=False))


if __name__ == "__main__":
    if "target" in sys.argv:
        target_data()
    if "stars" in sys.argv:
        one(controls_geometry(), "control", list(models))
    if "compare" in sys.argv:
        benchmark()
