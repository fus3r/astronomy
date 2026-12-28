"""Fit one common displacement on the sky to the native images of a visit.

For unresolved sources the fitted photocenter is free per exposure. A common
displacement and secondary-to-primary flux ratio determine the component
positions. Residuals are robust to cosmic rays. Scores are not chi-square.
"""

from twinepsf import *
from dataclasses import dataclass


@dataclass
class Source:
    id: str
    m: dict
    cx: int
    cy: int
    stamp: np.ndarray
    x: float
    y: float
    flux: float
    mat: np.ndarray


def centered(tag, m, z, q, r, x, y, L=9):
    # A common offset relative to the dither. Let each frame move in the fits.
    stamp, cx, cy = patch(z, q, r, x, y, L=L)
    i, j, v, s, k = stamp
    inside = ((i + cx - x) ** 2 + (j + cy - y) ** 2) < 5.4**2
    valid = inside & (k == 0) & np.isfinite(v)
    # Estimate the total counts for numerical scaling only.
    scale = max(100.0, np.sum(v[valid]) * 1.15)
    A = np.array([[m["xx"], m["xy"]], [m["yx"], m["yy"]]])
    return Source(tag, m, cx, cy, stamp, x - cx, y - cy, scale, A)


def locate(tags):
    rows, pics, stack = align(tags)
    v = ndi.gaussian_filter(stack, 0.85)
    j, i = np.indices(v.shape) - v.shape[0] // 2
    k = np.unravel_index(np.where(i * i + j * j < 50**2, v, -np.inf).argmax(), v.shape)
    x, y = i[k], j[k]
    # Iteratively recenter on the photocenter of a source possibly split over several pixels.
    for _ in range(3):
        w = np.maximum(0.0, np.minimum(stack, v[k] * 2.0) - 0.035 * v[k]) * np.exp(
            -0.5 * ((i - x) ** 2 + (j - y) ** 2) / 3.2**2
        )
        x = np.sum(w * i) / np.sum(w)
        y = np.sum(w * j) / np.sum(w)
    return x, y, float(v[k])


def getvisit(tags, xy=None):
    if xy is None:
        x, y, height = locate(tags)
        print(tags[0][:6], len(tags), "center", np.round([x, y, height], 3), flush=True)
    else:
        x, y = xy
    data = []
    for tag in tags:
        m, z, q, r = pull(tag)
        data.append(centered(tag, m, z, q, r, m["x"] + x, m["y"] + y))
    return data


def calibrator(d, p):
    # The stellar centers are known to much better than the size of the patch.
    i, j = I.copy(), J.copy()
    tag = d.obs_id
    m = dict(t=d.expt, mjd=d.mjd, sd=d.noise)
    return Source(
        tag, m, d.cx, d.cy, np.array([i, j, *p]), d.dx, d.dy, d.norm, np.eye(2) * 40.0
    )


def ranked(d):
    # Chronological order within visits even if selected by product name.
    return list(d.sort_values("t_min").obs_id)


def dataset(visit):
    if visit.startswith("iffc"):
        q = pd.read_csv(base / "literature.csv")
    else:
        q = pd.read_csv(base / "selection.csv")
    q = q[(q.visit == visit) & q.dataRights.eq("PUBLIC")]
    if "broad" in q:
        q = q[~q.broad]
    assert len(q) > 0 and q.t_max.max() < 61399
    return getvisit(ranked(q))


class Group:
    def __init__(self, data, profile, color=1.0, radius=5.8, sysfrac=0.03):
        ref, cv = template(profile) if isinstance(profile, str) else profile
        if len(ref) == 1:
            ref = np.concatenate([ref, np.zeros_like(ref)])
        self.p = basis(ref, 0.0, color - cv)
        self.s = ref[1]
        self.a = ref[3] if len(ref) >= 4 else None
        self.width = 6 if self.a is not None else 5
        self.data = data
        self.n = n = len(data)
        self.tag = data[0].id[:6]
        self.A = np.array([np.linalg.inv(d.mat) * 40.0 for d in data])
        collect = []
        for k, d in enumerate(data):
            i, j, v, r, b = d.stamp
            ok = (
                ((i - d.x) ** 2 + (j - d.y) ** 2 < radius**2)
                & (b == 0)
                & np.isfinite(v)
                & (r > 0.0)
            )
            err = np.hypot(r, sysfrac * np.maximum(0.0, v) + 0.00008 * d.flux)
            collect.append(np.array([np.full_like(i, k), i, j, v, err])[:, ok])
        h, self.i, self.j, self.v, self.err = np.concatenate(collect, axis=1)
        self.h = h.astype(int)
        self.idx = np.arange(len(h))
        self.start = np.array(
            [[d.x, d.y, 0.0, 0.0, 0.0, 0.0][: self.width] for d in data]
        ).ravel()
        self.flux = np.array([d.flux for d in data])
        self.noise = np.array([d.m["sd"] for d in data])
        self.inv = 1.0 / self.err
        self.N = self.width * n
        self.bd = np.tile([2.0, 2.0, 1.4, 2.5, 2.9, 2.8][: self.width], n)

    def eval(self, v, ratio, deriv=False):
        n = self.n
        h = self.h
        single = len(v) == self.N
        free = ratio is None
        if single:
            ratio = 0.0
        elif free:
            ratio = v[-1]
        w = ratio / (1.0 + ratio)
        R = np.zeros((n, 2)) if single else self.A @ v[self.N : self.N + 2]
        feats = v[: self.N].reshape(n, self.width).T
        X, Y, logf, bg, z = feats[:5]
        an = feats[5] if self.a is not None else np.zeros(n)
        F = self.flux * np.exp(logf)
        xx = self.i - X[h]
        yy = self.j - Y[h]
        u = R[h, 0]
        t = R[h, 1]

        def component(dx, dy, focus):
            q = np.array([dy * D + L, dx * D + L])

            def get(m):
                return map_coordinates(
                    m, q, order=3, prefilter=False, mode="constant", cval=0.0
                )

            a = get(self.p)
            s = get(self.s)
            p = a + focus * s
            if self.a is not None:
                wave = get(self.a)
                p += an[h] * wave
            else:
                wave = s * 0.0
            if not deriv:
                return p

            def offset(axis):
                eps = 0.006
                q[axis] -= eps * D
                lo = get(self.p) + focus * get(self.s)
                if self.a is not None:
                    lo += an[h] * get(self.a)
                q[axis] += eps * D * 2.0
                hi = get(self.p) + focus * get(self.s)
                if self.a is not None:
                    hi += an[h] * get(self.a)
                q[axis] -= eps * D
                return (lo - hi) / (0.012)

            return np.array([p, s, offset(1), offset(0), wave])

        a = component(xx + w * u, yy + w * t, z[h])
        b = component(xx - (1.0 - w) * u, yy - (1.0 - w) * t, z[h]) if not single else a
        full = (1.0 - w) * a + w * b
        if not deriv:
            return np.r_[
                (F[h] * full + self.noise[h] * bg[h] - self.v) * self.inv,
                z / 1.65,
                bg / 0.85,
                an / 1.3,
            ]
        dim = len(v)
        jac = np.zeros((len(h) + 3 * n, dim))
        for l, row in enumerate(
            [
                F[h] * full[2],
                F[h] * full[3],
                F[h] * full[0],
                self.noise[h],
                F[h] * full[1],
                F[h] * full[4],
            ][: self.width]
        ):
            jac[self.idx, h * self.width + l] = row * self.inv
        pos = np.arange(n)
        jac[len(h) + pos, self.width * pos + 4] = 1.0 / 1.65
        jac[len(h) + n + pos, self.width * pos + 3] = 1.0 / 0.85
        if self.a is not None:
            jac[len(h) + 2 * n + pos, self.width * pos + 5] = 1.0 / 1.3
        if not single:
            for j in range(2):
                dr = (b[2] - a[2]) * self.A[h, 0, j] + (b[3] - a[3]) * self.A[h, 1, j]
                jac[self.idx, self.N + j] = self.inv * F[h] * w * (1.0 - w) * dr
            if free:
                dw = b[0] - a[0] - u * full[2] - t * full[3]
                jac[self.idx, -1] = self.inv * F[h] * dw / (1.0 + ratio) ** 2
        return jac

    def solve(self, v, ratio=0.8, maxstep=4.2, max_nfev=70):
        lo = self.start - self.bd
        hi = self.start + self.bd
        if len(v) > self.N:
            lo = np.r_[lo, -maxstep, -maxstep]
            hi = np.r_[hi, maxstep, maxstep]
            if ratio is None:
                lo = np.r_[lo, 0.12]
                hi = np.r_[hi, 1.0]
        return least_squares(
            lambda x: self.eval(x, ratio),
            np.clip(v, lo + 1e-8, hi - 1e-8),
            jac=lambda x: self.eval(x, ratio, True),
            loss="soft_l1",
            bounds=(lo, hi),
            f_scale=2.0,
            x_scale="jac",
            max_nfev=max_nfev,
            xtol=1e-7,
            ftol=1e-9,
        )

    def search(self, ratio=0.8, maxstep=4.2, wide=False):
        one = self.solve(self.start)
        angle = np.arange(0.0, 2.0 * np.pi, np.pi / 8.0)
        u = np.array([np.sin(angle), np.cos(angle)]).T
        grid = np.vstack(
            [
                u * s
                for s in (
                    [0.4, 0.8, 1.35, 2.0, 2.8, 3.8] if wide else [0.35, 0.7, 1.0, 1.4]
                )
            ]
        )
        # Grid score with photocenters from the single-source reduction.
        score = []
        for r in grid:
            new = np.r_[one.x, r]
            q = self.eval(new, ratio)
            score.append(np.sum(np.hypot(q, 2.0)))
        order = np.argsort(score)
        seeds = []
        for k in order:
            if len(seeds) >= 3:
                break
            if all(
                abs(np.dot(grid[k], v))
                < 0.84 * np.linalg.norm(v) * np.linalg.norm(grid[k])
                for v in seeds
            ):
                seeds.append(grid[k])
        if wide:
            seeds.append(np.array([2.4, 1.4]))
        ans = []
        for r in seeds:
            for sign in [1.0, -1.0]:
                ans.append(self.solve(np.r_[one.x, sign * r], ratio, maxstep))
        return one, sorted(ans, key=lambda s: s.cost)

    def table(self, one, result, ratio):
        v = result.x
        u = v[self.N : self.N + 2] * 40.0
        cov = (
            np.linalg.pinv(result.jac.T @ result.jac)[
                self.N : self.N + 2, self.N : self.N + 2
            ]
            * 1600.0
        )
        f = v[: self.N].reshape(self.n, self.width).T
        return dict(
            n=self.n,
            e=u[0],
            nort=u[1],
            sep=np.linalg.norm(u),
            pa=np.degrees(np.arctan2(*u)) % 360,
            score=2.0 * (one.cost - result.cost),
            cost=result.cost * 2 / (len(self.h) + 2 * self.n),
            se=np.sqrt(cov[0, 0]),
            sn=np.sqrt(cov[1, 1]),
            en=cov[0, 1],
            ratio=v[-1] if ratio is None else ratio,
            focus=f[4].mean(),
            focusmax=np.max(abs(f[4])),
            aniso=f[5].mean() if self.a is not None else 0.0,
            maxmove=max(
                np.hypot(
                    *((v[: self.N] - self.start).reshape(self.n, self.width).T[:2])
                )
            ),
            flux=np.median(np.exp(f[2]) * self.flux),
            stop=result.status,
        )

    def sweep(self, wide=False):
        maxstep = 4.2 if wide else 1.65
        one, sol = self.search(0.8, maxstep, wide=wide)
        best = sol[0]
        rows = []
        for ratio in [0.8, 0.4, 0.6, 1.0, None]:
            if ratio == 0.8:
                s = best
            else:
                q = best.x.copy()
                r = q.copy()
                r[-2:] *= -1
                if ratio is None:
                    q = np.r_[q, 0.79]
                    r = np.r_[r, 0.79]
                s = min(
                    [self.solve(v, ratio, maxstep) for v in (q, r)],
                    key=lambda x: x.cost,
                )
            row = self.table(one, s, ratio)
            row["hyp"] = "free" if ratio is None else str(ratio)
            rows.append(row)
        return pd.DataFrame(rows)


def analyze(visit, profile):
    data = dataset(visit)
    g = Group(data, profile)
    out = g.sweep(wide=True)
    name = base / (visit + "-" + profile + "-groups.csv")
    out.to_csv(name, index=False)
    print(
        out[
            [
                "hyp",
                "e",
                "nort",
                "sep",
                "pa",
                "score",
                "cost",
                "se",
                "sn",
                "ratio",
                "focus",
                "focusmax",
                "flux",
            ]
        ]
        .round(3)
        .to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    for key in sys.argv[2:]:
        analyze(key, sys.argv[1])
