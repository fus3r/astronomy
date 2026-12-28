"""Inject a different PSF and a chosen spin into the moving stamps before differencing."""

from tessblind import *
from tessdiff import residuals, products


def inject(d, flux, xy, rng):
    key, t, p, q, c = d
    p = p + np.asarray(xy)[None, :]
    x, y = p.T
    b = [0.04, 0.132, 0.617, 0.705, 0.062, 0.218]
    g = psf(b, X - x[:, None, None], Y - y[:, None, None])
    # Approximate effective exposure, 20% lost to onboard rejection and dead time.
    exp = 0.79 * c * 86400
    inj = rng.poisson(g * flux[:, None, None] * exp) / exp
    frame = q["FLUX"].astype(float) + inj
    r, s = residuals((key, t, p, q, c), frame)
    data = dict(
        t=t, p=p, r=r, s=s, c=c, err=np.sqrt(q["FLUX_ERR"] ** 2 + inj / exp), raw=frame
    )
    return extract(data, PSF)


def run_injections(sectors):
    tables = []
    rng = np.random.default_rng(41373)
    for n in sectors:
        for d in products(n):
            key, t, p, q, c = d
            m, v = predictions(t)
            original = pd.read_csv("lc" + key + ".csv.gz")
            nominal = np.median(original.loc[original.okC, "fluxC"])
            print(key, "dose", nominal)
            for label, x, j in [("retro", -4.0, 0), ("pro", 4.0, 1), ("flat", -4.0, 2)]:
                dose = nominal * (1 + (m[:, j] if j < 2 else np.zeros(len(m))))
                f, e, ok = inject(d, dose, (x, 0.0), rng)
                a, imp, s, y, xx, w, xyt, xxt = gains(
                    t[ok], f[ok], 1 / e[ok] ** 2, m[ok]
                )
                tot = np.sum(w * y**2)
                rec = dict(
                    key=key,
                    n=ok.sum(),
                    model=label,
                    dose=nominal,
                    median=np.median(f[ok]),
                    aR=a[0],
                    aP=a[1],
                    retro=imp[:, 0].sum() / tot,
                    pro=imp[:, 1].sum() / tot,
                    control=imp[:, 2].sum() / tot,
                )
                print(rec)
                tables.append(rec)
                pd.DataFrame(tables).to_csv("tessinjections.csv", index=False)


if __name__ == "__main__":
    run_injections([44, 45, 92, 43])
