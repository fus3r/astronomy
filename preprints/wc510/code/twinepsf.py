"""An empirical pixel-integrated response and linear dependence on focus and color.

The reference coordinates are in native WFC3 UVIS2 C512C pixels. No upsampling
of science images, drizzle or interpolation of detector counts in the fits.
"""

from twinfield import *
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.ndimage import map_coordinates

D = 3.0
L = 26
SIDE = 2 * L + 1
K = SIDE**2


def inputdata(name):
    t = pd.read_csv(base / (name + ".csv"), float_precision="round_trip")
    with np.load(base / (name + ".npz")) as file:
        assert np.array_equal(t.obs_id, file["ids"])
        pix = file["data"]
    return t, pix


def accepted(d):
    return (
        (d.norm > 50000.0)
        & (d.peak < 64000)
        & (d.sat == 0)
        & (d.usable >= 0.6)
        & (d.c1 > 0.22)
        & (d.c1 < 0.46)
    )


def focus(d):
    return np.array((d.c1 - 0.36) / 0.03)


def position(t):
    return np.array([t.dx, t.dy, t.norm]).T


def weight(q):
    u = q * D + L
    j = np.floor(u).astype("i4")
    r = u - j
    B = (
        np.array(
            [
                (1.0 - r) ** 3,
                4.0 - 6.0 * r**2 + 3.0 * r**3,
                1.0 + 3.0 * r + 3.0 * r**2 - 3.0 * r**3,
                r**3,
            ]
        )
        / 6.0
    )
    return j + np.arange(-1, 3)[:, None], B


def spline(x, y):
    i, a = weight(x)
    j, b = weight(y)
    m = (j[:, None, :] * SIDE + i[None, :, :]).reshape(16, -1).T
    p = (b[:, None, :] * a[None, :, :]).reshape(16, -1).T
    assert m.min() >= 0 and m.max() < K
    return sparse.csr_matrix(
        (p.ravel(), m.ravel(), np.arange(0, 16 * (len(x) + 1), 16)), shape=(len(x), K)
    )


def prior(dim, smooth):
    # Prior on second differences. Outer wings have less curvature than the core.
    y, x = np.mgrid[-L : L + 1, -L : L + 1] / D
    eps = (0.034 / (1.0 + 0.32 * (x * x + y * y)) ** 2.25 + 0.000025).ravel() / smooth
    i = sparse.eye(SIDE)
    d = sparse.diags([1, -2, 1], [0, 1, 2], (SIDE - 2, SIDE))
    m = sparse.vstack(
        [sparse.kron(d, i), sparse.kron(i, d), sparse.eye(K) * 0.06], format="csr"
    )
    # Second differences on values with local curvature scale removed would
    # artificially flatten the central profile. Use row weights instead.
    g = (
        sparse.diags(
            np.r_[
                1.0 / eps.reshape(SIDE, SIDE)[1:-1].ravel(),
                1.0 / eps.reshape(SIDE, SIDE)[:, 1:-1].ravel(),
                1.0 / eps,
            ]
        )
        @ m
    )
    eye = g.T @ g
    return sparse.block_diag(
        [eye * fac for fac in (1.0, 13.0, 30.0, 18.0)[:dim]], format="csr"
    )


def sample(images, x, y):
    q = np.array([y * D + L, x * D + L])
    return np.array(
        [
            map_coordinates(
                coeff, q, order=3, prefilter=False, mode="constant", cval=0.0
            )
            for coeff in images
        ]
    )


def basis(images, f=0.0, color=0.0):
    return np.einsum("ijk,i->jk", images, np.array([1.0, f, color, 0.0])[: len(images)])


def evalxy(image, x, y):
    q = np.array([y * D + L, x * D + L])
    return map_coordinates(
        image, q, order=3, prefilter=False, mode="constant", cval=0.0
    )


def fit(d, pix, dim=3, smooth=1.0, steps=7, detail=False):
    a = position(d)
    m = np.array([np.ones(len(d)), focus(d), (d.star == "P330E").astype(float)])[:dim].T
    if dim >= 4:
        from twinmoments import shape

        moment = np.array(
            [shape(pix[i], r)["p1"] for i, r in enumerate(d.itertuples())]
        )
        m = np.column_stack([m, (moment + 0.010) / 0.07])
    if dim >= 3:
        m[:, 2] -= m[:, 2].mean()
    H0 = prior(dim, smooth)
    v, r, q = pix.transpose(1, 0, 2, 3)
    weights = np.ones_like(v)
    for k in range(steps):
        x = I - a[:, 0, None, None]
        y = J - a[:, 1, None, None]
        mask = (x * x + y * y < 7.7**2) & (q == 0) & (r > 0.0) & np.isfinite(v)
        hits = np.where(mask)[0]
        u, b = x[mask], y[mask]
        obs = v[mask]
        err = r[mask]
        flux = a[hits, 2]
        M = obs / flux
        # The allowance scales with intensity while retaining the floor in the wings.
        noise = np.hypot(err / flux, 0.000056 + 0.035 * np.maximum(M, 0.0))
        w = weights[mask] / noise
        B = spline(u, b)
        X = sparse.hstack(
            [B.multiply((w * m[hits, i])[:, None]) for i in range(dim)], format="csr"
        )
        sol = spsolve((X.T @ X + H0).tocsc(), X.T @ (M * w), permc_spec="MMD_AT_PLUS_A")
        images = sol.reshape(dim, SIDE, SIDE)
        resid = M - (X @ sol) / w
        std = resid / noise
        weights[mask] = np.minimum(1.0, 3.5 / np.maximum(abs(std), 1.0e-10))
        if detail:
            print(
                k,
                "error",
                np.round(np.percentile(abs(std), [50, 90, 99]), 3),
                np.round(images[:, L, L], 5),
                flush=True,
            )
        if k == steps - 1:
            break
        # One bounded linearized x, y, flux step per image.
        # Remove the arbitrary common shift and normalisation.
        jac = [(X @ sol) / w]
        for dx, dy in [(1.0, 0.0), (0.0, 1.0)]:
            plus = sample(images, u + 0.01 * dx, b + 0.01 * dy)
            minus = sample(images, u - 0.01 * dx, b - 0.01 * dy)
            jac.append(((minus - plus) * m[hits].T).sum(0) * 50.0)
        A = np.array(jac[1:] + [jac[0]]).T
        ww = weights[mask] ** 2 / noise**2
        C = np.stack(
            [
                np.bincount(hits, weights=ww * A[:, i] * A[:, j])
                for i in range(3)
                for j in range(3)
            ]
        ).T.reshape(-1, 3, 3)
        f = np.stack(
            [np.bincount(hits, weights=ww * A[:, i] * resid) for i in range(3)]
        ).T
        yshift = np.linalg.solve(C, f[..., None])[..., 0]
        yshift -= yshift.mean(axis=0)
        a[:, :2] += np.clip(0.85 * yshift[:, :2], -0.05, 0.05)
        a[:, 2] *= 1.0 + np.clip(0.85 * yshift[:, 2], -0.02, 0.02)
    return images, a


def train(name, label, dim=3, omit="", smooth=1.0, steps=7):
    d0, p0 = inputdata(name)
    sel = (accepted(d0) & (d0.star != omit)).to_numpy()
    d = d0[sel].reset_index(drop=True)
    pix = p0[sel]
    frac = (d.star == "P330E").mean()
    print(
        name,
        label,
        "standards",
        len(d),
        "dim",
        dim,
        "solar fraction",
        round(frac, 4),
        flush=True,
    )
    ref, a = fit(d, pix, dim, smooth, steps, detail=True)
    np.savez_compressed(
        base / (label + ".npz"),
        ids=d.obs_id.to_numpy(str),
        p=a,
        images=ref,
        center=frac,
    )


def template(label):
    with np.load(base / (label + ".npz")) as f:
        return f["images"], float(f["center"])


if __name__ == "__main__":
    train(*sys.argv[1:3], int(sys.argv[3]), *sys.argv[4:])
