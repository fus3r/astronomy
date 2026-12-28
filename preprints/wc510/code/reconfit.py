"""Likelihood comparisons of all assignments of three detections to four shadows."""

from reconplane import *
import ctypes as ct
from scipy.optimize import differential_evolution

# Center of each 200 km search box, approximate published shadow coordinates, rounded to 10 km.
C = np.array([[-1190.0, 2420.0], [-410.0, 2660.0], [-1150.0, 2760.0]])
# First two centers refer to different bodies crossing one star, first and last
# to one body crossing different stars. Fourth follows by parallelogram closure.
orders = {
    "M5": (0, 2, 1),
    "T5": (0, 1, 2),
    "M6": (1, 2, 0),
    "T6": (1, 0, 2),
    "P3": (2, 0, 1),
    "T3": (2, 1, 0),
}


def table(d, weights=None):
    if weights is None:
        weights = 1.0 / d.err.to_numpy() ** 2
    v = d.exposure.to_numpy()
    a = np.column_stack(
        [d.x, d.y, d.vx * v, d.vy * v, weights, 1.0 - d.flux, pd.factorize(d.site)[0]]
    )
    assert np.all(np.diff(a[:, 6]) >= 0) and np.all(
        (np.diff(a[:, 0]) >= 0) | (np.diff(a[:, 6]) > 0)
    )
    return np.ascontiguousarray(a, dtype="float64")


def load(path="projected.csv.gz"):
    return pd.read_csv(root / path).sort_values(["site", "time"]).reset_index(drop=True)


def shapes(ratio, pa):
    # position angle is east of north, in radians. Radius preserves area.
    s, c = np.sin(pa), np.cos(pa)
    return np.stack(
        (
            s * s * ratio + c * c / ratio,
            s * c * (ratio - 1.0 / ratio),
            c * c * ratio + s * s / ratio,
        ),
        axis=-1,
    )


def model(v, code):
    v = np.atleast_2d(v)
    m = len(v)
    i, j, k = orders[code]
    xy = v[:, :6].reshape(-1, 3, 2)
    a = np.empty((m, 4, 7))
    a[:, 0, :2] = xy[:, i]
    a[:, 1, :2] = xy[:, j]
    a[:, 2, :2] = xy[:, k]
    a[:, 3, :2] = xy[:, j] + xy[:, k] - xy[:, i]
    a[:, :2, 2] = a[:, 2:, 2] = v[:, 6:8]
    a[:, :2, 3] = v[:, 8:9]
    a[:, 2:, 3] = 1.0 - v[:, 8:9]
    if v.shape[1] == 9:
        a[:, :, 4:] = [1.0, 0.0, 1.0]
    else:
        z = shapes(v[:, 9:11], v[:, 11:13])
        a[:, :2, 4:] = a[:, 2:, 4:] = z
    return a


class Scores:
    def __init__(self, d, weights=None):
        self.data = table(d, weights)
        self.sites = d.site.unique()
        self.lib = ct.CDLL(str(root / "lik.so")).scores
        p = np.ctypeslib.ndpointer(dtype="float64", flags="C_CONTIGUOUS")
        self.lib.argtypes = (ct.c_int, ct.c_int, p, p, p, ct.c_int)
        self.lib.restype = None

    def raw(self, z, per=False):
        assert z.shape[1:] == (4, 7)
        a = np.empty((len(z), len(self.sites))) if per else np.empty(len(z))
        self.lib(len(self.data), len(z), self.data, z, a, int(per))
        return a

    def __call__(self, v, code, per=False):
        return self.raw(model(v, code), per)


def vectors(x, code):
    z = model(x, code)
    v = z[:, 1, :2] - z[:, 0, :2]
    w = z[:, 0, :2] - z[:, 2, :2]
    return np.column_stack([v, w]) / K


def flux(d, z):
    # Independent NumPy solution of the quadratic for each exposure.
    u = d.vx.to_numpy()
    v = d.vy.to_numpy()
    dur = d.exposure.to_numpy()
    ranges = []
    for cx, cy, r, f, a, b, c in z:
        x = d.x.to_numpy() - cx
        y = d.y.to_numpy() - cy
        A = a * u * u + 2 * b * u * v + c * v * v
        B = a * u * x + b * (x * v + y * u) + c * v * y
        D = a * x * x + 2 * b * x * y + c * y * y - r * r
        w = np.sqrt(np.maximum(0.0, B * B - A * D))
        ranges.append(
            [np.clip(q / dur, -0.5, 0.5) for q in [(-B - w) / A, (-B + w) / A]]
        )
    m = np.ones(len(d))
    for j in [0, 2]:
        (x, y), (u, v) = ranges[j : j + 2]
        same = np.maximum(0.0, np.minimum(y, v) - np.maximum(x, u))
        m -= z[j, 3] * (y - x + v - u - same)
    return m


def sign(d, l):
    # Table 8 gives physical coordinates. The shadow offset has opposite sign to the stellar offset.
    rows = []
    for which, shift in [("table8", B), ("figure6", -B)]:
        for f in [1.0 / 2.1, 1.0 / 2.0, 1.1 / 2.1]:
            x = np.r_[A, A + shift, A + U, 90.5, 69.0, f]
            z = model(x, "M5")[0]
            m = flux(d, z)
            gain = likelihood(d, m) - likelihood(d, np.ones(len(d)))
            np.testing.assert_allclose(l(x, "M5"), gain, atol=1.0e-9)
            rows.append(
                dict(
                    which=which,
                    fp=f,
                    logL=likelihood(d, m),
                    gain=gain,
                    **dict(zip(l.sites, l(x, "M5", True)[0])),
                )
            )
    pd.DataFrame(rows).to_csv(root / "sign.csv", index=False)
    print(pd.DataFrame(rows).round(2).to_string(index=False))


def test(d, l):
    rng = np.random.default_rng(2651)
    x = np.column_stack(
        [
            C.ravel() + rng.uniform(-100, 100, (72, 6)),
            rng.uniform(10, 260, (72, 2)),
            rng.uniform(0.0, 1.0, 72),
            rng.uniform(0.5, 1.0, (72, 2)),
            rng.uniform(0.0, np.pi, (72, 2)),
        ]
    )
    for code in orders:
        for y in [x, x[:, :9]]:
            a = l(y, code)
            z = model(y, code)
            b = np.array([likelihood(d, flux(d, r)) - likelihood(d, 1.0) for r in z])
            np.testing.assert_allclose(a, b, rtol=0.0, atol=2.0e-8)
            np.testing.assert_allclose(
                l(y, code, True).sum(axis=1), a, rtol=0.0, atol=1.0e-9
            )
    # Force nonoverlap under both exchanges.
    x[:, 6:8] = 65.0
    x[:, 8] = 0.5
    x[:, :6] = C.ravel() + rng.uniform(-20, 20, (len(x), 6))
    x[:, 10] = x[:, 9]
    x[:, 12] = x[:, 11]
    for p, r in [("M5", "T5"), ("M6", "T6"), ("P3", "T3")]:
        np.testing.assert_allclose(l(x, p), l(x, r), rtol=0.0, atol=1.0e-9)
    print("Independent finite-integration checks pass", flush=True)


def search(l, key="circle", n=3):
    results = []
    for code in orders:
        if key == "equal" and code.startswith("T"):
            continue

        def convert(y):
            y = np.atleast_2d(y)
            if key == "equal":
                return np.column_stack([y[:, :7], y[:, 6], np.full(len(y), 0.5)])
            return y

        bounds = [(v - 100, v + 100) for v in C.ravel()] + (
            [(42.0, 113.0)]
            if key == "equal"
            else [(15.0, 165.0), (15.0, 165.0), (0.05, 0.95)]
        )
        if key == "ellipse":
            bounds += [(0.6, 1.0), (0.6, 1.0), (0.0, np.pi), (0.0, np.pi)]
        for seed in range(n):
            opt = differential_evolution(
                lambda y: -l(convert(y.T), code),
                bounds,
                vectorized=True,
                polish=False,
                seed=seed + 211,
                popsize=14,
                maxiter=300,
                tol=1.0e-7,
                updating="deferred",
            )
            x = convert(opt.x)[0]
            u = vectors(x, code)[0]
            row = dict(
                model=code,
                seed=seed,
                gain=-opt.fun,
                e=u[0],
                n=u[1],
                sep=np.hypot(*u[:2]),
                pa=np.degrees(np.arctan2(*u[:2])) % 360.0,
                eastStar=u[2],
                northStar=u[3],
                sepStar=np.hypot(*u[2:]),
                paStar=np.degrees(np.arctan2(*u[2:])) % 360.0,
                **dict(zip("x1 y1 x2 y2 x3 y3 r1 r2 p q1 q2 phi1 phi2".split(), x)),
                **dict(zip(l.sites, l(x, code, True)[0])),
            )
            results.append(row)
    q = pd.DataFrame(results)
    q.to_csv(root / ("maximum-" + key + ".csv"), index=False)
    print(
        key,
        q.sort_values("gain", ascending=False)
        .drop_duplicates("model")[
            [
                "model",
                "gain",
                "e",
                "n",
                "sep",
                "pa",
                "sepStar",
                "paStar",
                "r1",
                "r2",
                "p",
            ]
        ]
        .round(3)
        .to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    d = load()
    l = Scores(d)
    if "check" in sys.argv:
        print("Null log likelihood", likelihood(d, 1.0))
        sign(d, l)
        test(d, l)
    for k in ["equal", "circle", "ellipse"]:
        if k in sys.argv:
            search(l, k)
