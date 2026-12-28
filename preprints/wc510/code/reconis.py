"""Direct importance integration using multivariate Student proposals.
A normalization check independent of the annealing path, using separate random draws.
"""

from reconjoin import *
from scipy.special import gammaln
from scipy.linalg import solve_triangular

lg2pi = np.log(2.0 * np.pi)


def dens(y, h, width):
    x = y[:, :6]
    a = y[:, 6]
    b = y[:, 7]
    f = y[:, 8]
    r2 = a * a + b * b
    p = 664.5**2 * 10.0 ** (-0.4 * h) / r2
    low = ndtr((0.02 - 0.072) / 0.076)
    hi = ndtr((1.0 - 0.072) / 0.076)
    ok = (
        (np.abs(x - C.ravel()) <= width).all(axis=1)
        & (a > 0)
        & (b > 0)
        & (f >= 0)
        & (f <= 1)
        & (p >= 0.02)
        & (p <= 1.0)
    )
    # H,g,p -> H,r1,r2. Absolute Jacobian of (p,g) w.r.t. radii is 4 p r1 r2 / R^4.
    jac = 4.0 * p * a * b / r2**2
    logp = -6.0 * np.log(2.0 * width) - lg2pi - np.log(0.3 * 0.076 * (hi - low))
    logp = (
        logp
        - 0.5 * (((h - 7.2) / 0.3) ** 2 + ((p - 0.072) / 0.076) ** 2)
        + np.log(np.maximum(jac, 1.0e-300))
    )
    if y.shape[1] > 9:
        ok &= ((y[:, 9:11] >= 0.6) & (y[:, 9:11] <= 1.0)).all(axis=1) & (
            (y[:, 11:13] >= 0) & (y[:, 11:13] <= np.pi)
        ).all(axis=1)
        logp -= 2.0 * np.log(0.4 * np.pi)
    return np.where(ok, logp, -np.inf)


class Student:
    def __init__(self, a, nu=7.0, scale=1.0):
        self.cen = np.mean(a, axis=0)
        self.L = np.linalg.cholesky(np.cov(a.T)) * scale
        self.nu = nu
        self.d = a.shape[1]
        self.const = (
            gammaln(0.5 * (nu + self.d))
            - gammaln(0.5 * nu)
            - 0.5 * self.d * np.log(np.pi * nu)
            - np.log(np.diag(self.L)).sum()
        )

    def sample(self, rng, n):
        z = (
            rng.normal(size=(n, self.d))
            / np.sqrt(rng.chisquare(self.nu, n) / self.nu)[:, None]
        )
        return self.cen + z @ self.L.T

    def logpdf(self, t):
        u = solve_triangular(self.L, (t - self.cen).T, lower=True)
        return self.const - 0.5 * (self.nu + self.d) * np.log1p(
            np.sum(u * u, axis=0) / self.nu
        )


def mixture(rng, models, weights, n):
    t = np.concatenate(
        [q.sample(rng, int(k)) for q, k in zip(models, rng.multinomial(n, weights))]
    )
    logpdf = logsumexp(
        np.vstack([m.logpdf(t) + np.log(w) for m, w in zip(models, weights)]), axis=0
    )
    return t, logpdf


def inputs(key, code):
    a = []
    for f in sorted(root.glob(f"samples-{key}-{code}-*.npz")):
        u = np.load(f)
        a.append(np.column_stack([u["y"], u["h"]]))
    return np.vstack(a)


def measure(key, code, l, n, seed):
    a = inputs(key, code)
    if a.shape[1] > 10:
        # Draw nuisance shapes directly from the prior. Their angles are periodic.
        a = np.column_stack([a[:, :9], a[:, -1]])
    models = [Student(a), Student(a, nu=4.0, scale=1.5)]
    rng = np.random.default_rng(seed)
    tabs = []
    for k in range(n):
        t, logq = mixture(rng, models, [0.90, 0.10], 8192)
        y = t[:, :9]
        h = t[:, -1]
        lp = dens(y, h, 150.0 if key == "wide" else 100.0)
        ok = np.isfinite(lp)
        y = y[ok]
        if key == "ellipse":
            y = np.column_stack(
                [
                    y,
                    rng.uniform(0.6, 1.0, (len(y), 2)),
                    rng.uniform(0.0, np.pi, (len(y), 2)),
                ]
            )
        ell = l(y, code)
        logw = ell + lp[ok] - logq[ok]
        mag = 5 * np.log10(y[:, 6] / y[:, 7])
        r = np.column_stack(
            [
                logw,
                logw - 0.5 * ((np.abs(mag) - 0.23) / 0.08) ** 2,
                logw - 0.5 * ((mag - 0.23) / 0.08) ** 2,
                logw - 0.5 * ((mag + 0.23) / 0.08) ** 2,
            ]
        )
        for j, name in enumerate(["free", "either", "direct", "reverse"]):
            p = r[:, j]
            w = np.exp(p - p.max())
            tot = w.sum()
            z = logsumexp(p) - np.log(8192.0)
            tabs.append(
                dict(
                    model=code,
                    key=key,
                    seed=seed,
                    block=k,
                    mode=name,
                    logz=z,
                    ess=tot**2 / (w @ w),
                    maxw=w.max() / tot,
                    peak=ell.max(),
                    n=len(ell),
                )
            )
    return pd.DataFrame(tabs)


def calc(key, n=32):
    d = load("track.csv.gz" if key == "track" else "projected.csv.gz")
    q = d[(d.time < -340.0) | (d.time > -100.0)]
    w = None
    if key.startswith("no"):
        d = d[d.site != key[2:]]
    if key == "rms":
        scale = ((q.flux - 1.0) ** 2 / q.err**2).groupby(q.site).mean()
        w = 1.0 / (d.err.to_numpy() ** 2 * d.site.map(scale).to_numpy())
    if key == "flat":
        w = 1.0 / d.site.map(q.groupby("site").err.median()).to_numpy() ** 2
    l = Scores(d, w)
    a = []
    for j, code in enumerate(orders):
        b = measure(key, code, l, n, 76251 + j)
        a.append(b)
        print(key, code, b.logz.max(), flush=True)
    t = pd.concat(a)
    t.to_csv(root / f"importance-{key}.csv", index=False)
    m = t.groupby(["model", "mode"])

    def summarize(q):
        z = q.logz.to_numpy()
        v = np.exp(z - z.max())
        return pd.Series(
            dict(
                logz=np.log(v.mean()) + z.max(),
                se=v.std(ddof=1) / np.sqrt(len(v)) / v.mean(),
                eff=v.sum() ** 2 / (v @ v),
                ess=(v.sum() ** 2) / np.sum(v * v / q.ess),
                maxweight=np.max(q.maxw * v) / v.sum(),
            )
        )

    s = m.apply(summarize, include_groups=False).reset_index()
    s.to_csv(root / f"evidence-{key}.csv", index=False)
    print(s.pivot(index="model", columns="mode", values="logz").round(3).to_string())
    print(s[s["mode"] == "free"].round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        calc(key)
