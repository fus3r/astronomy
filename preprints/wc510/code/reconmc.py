"""Sample local orbit families against the 5,121 fluxes and five Hubble visits.
Importance weights account for the original size, albedo and position priors.
"""

from reconis import *
from twinorbit import REF, kepler, elements, BASE, DAY, G
from scipy.optimize import least_squares

TAU = 2.0 * np.pi


def columns(z):
    f, e, m, p, q = elements(z)
    a = np.linalg.norm(p, axis=1)
    normal = np.cross(p, q) / a[:, None] ** 2
    node = np.arctan2(normal[:, 0], -normal[:, 1])
    o = np.column_stack([np.cos(node), np.sin(node), np.zeros(len(z))])
    s = np.cross(normal, o)
    w = np.arctan2(np.sum(s * p, axis=1), np.sum(o * p, axis=1))
    return np.column_stack(
        [
            np.log(f),
            np.log(a),
            normal[:, 2],
            node,
            (m + w + np.pi) % TAU - np.pi,
            e * np.cos(w),
            e * np.sin(w),
        ]
    )


def cart(x):
    f, a, c, node, lam, h, k = np.atleast_2d(x).T
    f = np.exp(f)
    a = np.exp(a)
    w = np.arctan2(k, h)
    e = np.hypot(k, h)
    b, d = np.cos(node), np.sin(node)
    o = np.column_stack([b, d, np.zeros_like(b)])
    s = np.column_stack([-c * d, c * b, np.sqrt(np.maximum(0.0, 1.0 - c * c))])
    p = (a * np.cos(w))[:, None] * o + (a * np.sin(w))[:, None] * s
    q = -(a * np.sin(w))[:, None] * o + (a * np.cos(w))[:, None] * s
    return f, a, e, lam - w, p, q


def evaluate(x, pr, t):
    f, a, e, m, p, q = cart(x)
    xx, yy = kepler(TAU * f[:, None] * t[None, :] + m[:, None], e[:, None])
    v = xx[:, :, None] * p[:, None, :] + yy[:, :, None] * q[:, None, :]
    return np.einsum("tji,kti->ktj", pr, v)


def prepare(d):
    return projection(d), (d.tdb.to_numpy() - 60983.456) / BASE


def signed(z):
    return np.where(
        z.swap.to_numpy()[:, None] & np.array([1, 2, 4, 0, 8, 16])[None, :], -1.0, 1.0
    )


def constants(d):
    return np.vstack([d[["e", "n"]].to_numpy(), [0.0, 0.0]])


def validate(d):
    o = occultation()
    data = pd.concat([d, o], ignore_index=True)
    for code in orders:
        z = pd.read_csv(root / f"final6-{code}-groups.csv")
        pred = calculate(z, data)
        x = columns(z)
        r = evaluate(x, *prepare(data))
        np.testing.assert_allclose(r, pred, rtol=0.0, atol=2.0e-8)
        m1, m2, m3, _, p, q = cart(x)
        assert np.max(abs(m1 - z.freq)) < 1.0e-8 and np.max(abs(m2 - z.a)) < 1.0e-8
        print(code, len(z), np.max(abs(r - pred)))


def conditional(code, key="circle"):
    # Propose the eight remaining parameters given a projected separation, using
    # a linear regression on an approximate sample from the occultation alone.
    a = inputs(key, code)
    i, j, k = orders[code]
    u = vectors(a[:, :9], code)[:, :2]
    h = a[:, [2 * i, 2 * i + 1, 2 * k, 2 * k + 1, 6, 7, 8, 9]]
    fit = np.linalg.lstsq(np.column_stack([np.ones(len(u)), u]), h, rcond=None)[0]
    residual = h - np.column_stack([np.ones(len(u)), u]) @ fit

    def derive(v, t):
        b = t + np.column_stack([np.ones(len(v)), v]) @ fit
        y = np.empty((len(v), 9))
        y[:, 2 * i : 2 * i + 2] = b[:, :2]
        y[:, 2 * k : 2 * k + 2] = b[:, 2:4]
        y[:, 2 * j : 2 * j + 2] = b[:, :2] + K * v
        y[:, 6:9] = b[:, 4:7]
        return y, b[:, 7]

    check, ch = derive(u, residual)
    np.testing.assert_allclose(check, a[:, :9], atol=1.0e-9)
    return (
        u.mean(axis=0),
        np.linalg.inv(np.linalg.cholesky(np.cov(u.T))),
        Student(residual, nu=8.0, scale=0.97),
        derive,
    )


class Density:
    def __init__(self, mu, cov, scale=1.0, nu=7.0):
        self.cen = mu
        self.L = np.linalg.cholesky(cov) * scale
        self.nu = nu
        self.d = len(mu)
        self.const = (
            gammaln(0.5 * (nu + self.d))
            - gammaln(0.5 * nu)
            - 0.5 * self.d * np.log(np.pi * nu)
            - np.log(np.diag(self.L)).sum()
        )

    sample = Student.sample
    logpdf = Student.logpdf


def moments(x, logw):
    w = np.exp(logw - logsumexp(logw))
    m = w @ x
    cov = (x - m).T @ (w[:, None] * (x - m))
    return m, cov


def ess(w):
    w = w / np.sum(w)
    return 1.0 / np.sum(w * w)


def report(stats, w):
    out = {}
    for k, v in stats.items():
        ind = np.argsort(v)
        p = np.cumsum(w[ind])
        p /= p[-1]
        q = np.interp([0.025, 0.16, 0.50, 0.84, 0.975], p, v[ind])
        for a, b in zip(["_025", "_lo", "", "_hi", "_975"], q):
            out[k + a] = b
    return out


class Joint:
    def __init__(self, d, code):
        self.code = code
        self.d = d
        self.data = pd.concat([d, occultation()], ignore_index=True)
        self.axes = prepare(self.data)
        self.future = prepare(pd.read_csv(root / "reserved-time.csv"))
        self.raw = Scores(load())
        self.mu, self.W, self.noise, self.convert = conditional(code)
        self.obs = constants(d)
        self.obs[-1] = self.mu
        self.sigma = d.sigma.to_numpy()[None, :, None]

    def family(self, z):
        assert len(z) == 1
        self.sign = signed(z)[0]
        self.mask = int(z.swap.iloc[0])
        self.start = columns(z)[0]

        def miss(x):
            p = evaluate(x, *self.axes)[0] * self.sign[:, None] - self.obs
            return np.r_[(p[:5] / self.sigma[0]).ravel(), self.W @ p[5]]

        opt = least_squares(
            miss,
            self.start,
            x_scale="jac",
            max_nfev=300,
            ftol=1.0e-10,
            xtol=1.0e-11,
            gtol=1.0e-9,
        )
        assert np.sum(opt.fun**2) <= z.loss.iloc[0] + 1.0e-4
        self.cen = opt.x
        self.cov = np.linalg.inv(opt.jac.T @ opt.jac)
        self.origin = Density(self.cen, self.cov, 1.0)
        self.cost = np.sum(opt.fun**2)

    def draw(self, n, seed, alt=None):
        rng = np.random.default_rng(seed)
        if alt is None:
            x, lq = mixture(rng, [self.origin], [1.0], n)
        else:
            x, lq = mixture(rng, [self.origin, alt], [0.28, 0.72], n)
        f, a, e, m, p, q = cart(x)
        mass = (TAU * f / (BASE * DAY)) ** 2 * a**3 / G / 1.0e18
        ok = (
            (np.abs(x[:, 2]) < 1.0)
            & (e < 0.975)
            & (a * (1.0 - e) >= 170.0)
            & (mass >= 1.12)
            & (mass <= 15.68)
        )
        # One local period mode. Adjacent integer-cycle aliases across 2018 are
        # separated by about 0.257 in frequency (cycles per 650 days).
        ok &= np.abs(f - np.exp(self.cen[0])) < 0.115
        x = x[ok]
        lq = lq[ok]
        p = evaluate(x, *self.axes) * self.sign[None, :, None]
        hsq = np.sum(((p[:, :5] - self.obs[:5]) / self.sigma) ** 2, axis=(1, 2))
        u = p[:, -1]
        t = self.noise.sample(rng, len(x))
        y, h = self.convert(u, t)
        # Conditioning on u trades two position coordinates in km for mas.
        lp = dens(y, h, 100.0) + 2.0 * np.log(K) - lq - self.noise.logpdf(t)
        keep = np.isfinite(lp) & (hsq < 500.0)
        x = x[keep]
        y = y[keep]
        h = h[keep]
        lp = lp[keep]
        hsq = hsq[keep]
        l = self.raw(y, self.code)
        # Orbit prior constant in these seven elements. The h,k disk is
        # uniform in eccentricity squared. The other coordinates are uniform in
        # log period, log mass, cosine of inclination, node and mean longitude.
        logw = lp + l - 0.5 * hsq
        return x, y, h, l, hsq, logw

    def batch(self, n, seed, destination=None, adapt=True):
        alt = None
        if adapt:
            for j in range(2):
                x, y, h, ell, sq, lw = self.draw(8192, seed + 17 + j, alt)
                if len(x) < 20:
                    break
                # Regularized update, only for the proposal. Estimate with fresh draws.
                center, cov = moments(x, np.minimum(lw, np.quantile(lw, 0.997)))
                alt = Density(center, cov + 0.05 * self.cov, 1.08)
        x, y, h, ell, hsq, lw = self.draw(n, seed, alt)
        w = np.exp(lw - logsumexp(lw))
        f, a, e, m, p, q = cart(x)
        mass = (TAU * f / (BASE * DAY)) ** 2 * a**3 / G / 1.0e18
        vol = (y[:, 6] ** 3 + y[:, 7] ** 3) * (4.0 * np.pi / 3.0)
        density = mass * 1.0e6 / vol
        row = dict(
            model=self.code,
            swap=self.mask,
            n=n,
            seed=seed,
            retained=len(lw),
            cost=self.cost,
            ess=ess(w),
            maxweight=w.max(),
            logweight=logsumexp(lw) - np.log(n),
        )
        rates = dict(uniform=1.0 / (2.0 * e), low=np.exp(-0.5 * (e / 0.10) ** 2) / 0.02)
        for k, r in rates.items():
            row["shift_" + k] = np.log(np.sum(w * r))
            row["ess_" + k] = ess(w * r)
        u = fields(y, self.code)
        stats = dict(
            period=BASE / f,
            a=a,
            ecc=e,
            mass=mass,
            density=density,
            rp=a * (1.0 - e),
            occ=u["sep"],
            ast=hsq,
            flux=ell,
            d1=u["d1"],
            d2=u["d2"],
            fp=u["fp"],
            sepStar=u["sepStar"],
            paStar=u["paStar"],
        )
        future = evaluate(x, *self.future)
        for j, k in enumerate(["02", "06", "12"]):
            E, N = future[:, j].T
            stats["sep" + k] = np.hypot(E, N)
            stats["pa" + k] = np.degrees(np.arctan2(E, N)) % 360.0
        row.update(report(stats, w))
        if destination:
            np.savez_compressed(
                root / (destination + ".npz"), x=x, y=y, h=h, ell=ell, hsq=hsq, lw=lw
            )
        return row


def run(key="pilot", draws=32768, rep=1):
    d = pd.read_csv(base / "final5-visits.csv")
    validate(d)
    out = []
    for j, code in enumerate(["T5", "T3", "M5", "M6", "P3", "T6"]):
        z = pd.read_csv(root / f"final6-{code}-groups.csv").query("circ==0").copy()
        obj = Joint(d, code)
        obj.family(z.iloc[[0]])
        for i in range(rep):
            res = obj.batch(draws, 60721 + 100 * j + i, f"{key}-{code}-{i}")
            print(
                code,
                i,
                {
                    k: round(res[k], 6)
                    for k in [
                        "cost",
                        "ess",
                        "maxweight",
                        "logweight",
                        "shift_uniform",
                        "period",
                        "ecc",
                        "mass",
                        "density",
                        "fp",
                    ]
                },
                flush=True,
            )
            out.append(res)
    pd.DataFrame(out).to_csv(root / (key + "-summaries.csv"), index=False)


if __name__ == "__main__":
    run(sys.argv[1], *map(int, sys.argv[2:]))
