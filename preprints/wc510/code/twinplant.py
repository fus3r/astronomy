"""Cross-validated astrometry checks using the actual F350LP standard images."""

from twingroup import *
from dataclasses import replace


def folds(d, n=6):
    for star, q in d.groupby("star"):
        split = np.array_split(
            q.sort_values("mjd").index, max(1, int(np.round(len(q) / n)))
        )
        for j, ids in enumerate(split):
            yield star, j, ids.to_numpy()


def withheld(d, p, omit, dim=2):
    train = (d.star != omit).to_numpy()
    if dim == 3 and not any(d.star[train] == "P330E"):
        dim = 2
    if np.sum(train) < 12:
        raise ValueError(omit)
    images, adj = fit(d[train], p[train], dim=dim)
    return images, float((d.star[train] == "P330E").mean())


def shifted(v, dx, dy):
    return np.fft.ifft2(ndi.fourier_shift(np.fft.fft2(v), (dy, dx))).real


def render(a, offset, ratio, flux, rng, action="fourier", noise=5.8):
    # No interpolation for a single source. The interpolation test uses an odd
    # window, with both components shifted symmetrically about the photocenter.
    i, j, y, err, bad = a.stamp
    v = y / a.flux
    dx, dy = offset / 40.0
    h = ratio / (1.0 + ratio)
    if np.hypot(dx, dy) > 0:
        if action == "fourier":
            g = lambda x, y: shifted(v, x, y)
        elif action == "cubic":
            g = lambda x, y: ndi.shift(v, (y, x), order=3, mode="constant", cval=0.0)
        else:
            raise KeyError(action)
        z = (1 - h) * g(-dx * h, -dy * h) + h * g(dx * (1 - h), dy * (1 - h))
    else:
        z = v
    value = z * flux
    pos = np.maximum(value, 0.0)
    # Retain negative expectations due to interpolation in the synthetic tests.
    new = value + rng.poisson(pos) - pos + rng.normal(0.0, noise, pos.shape)
    sd = np.sqrt(np.maximum(0.0, new) + noise**2)
    return replace(
        a, m={**a.m, "sd": noise}, stamp=np.array([i, j, new, sd, bad]), flux=flux
    )


def primary(data, profile, wide, extra=False, color=1.0, step=None):
    g = Group(data, profile, color=color)
    ms = step if step is not None else (4.2 if wide else 1.65)
    one, sol = g.search(0.8, ms, wide=wide)
    best = sol[0]
    row = g.table(one, best, 0.8)
    opp = [s for s in sol if np.dot(s.x[-2:], best.x[-2:]) < 0.0]
    row["alt"] = 2.0 * (opp[0].cost - best.cost) if opp else np.nan
    if extra:
        q = best.x.copy()
        r = q.copy()
        r[-2:] *= -1.0
        u = min(
            [g.solve(np.r_[w, 0.79], None, ms) for w in (q, r)], key=lambda x: x.cost
        )
        row.update({"free_" + k: v for k, v in g.table(one, u, None).items()})
    return row


def controls(which, tag, detail=False, dim=2):
    d, p = inputdata(which)
    ok = accepted(d).to_numpy()
    d = d[ok].reset_index(drop=True)
    p = p[ok]
    rng = np.random.default_rng(2026122718)
    rows = []
    profiles = {}
    for star, j, idx in folds(d):
        if star not in profiles:
            profiles[star] = withheld(d, p, star, dim)
        psf = profiles[star]
        group = [calibrator(d.iloc[k], p[k]) for k in idx]
        angles = [109.0, 157.0, 37.0] if detail else [109.0]
        print(star, j, len(group), flush=True)
        for action in ["fourier", "cubic"] if detail else ["fourier"]:
            for theta in angles:
                for sep in (
                    0.0,
                    10.0,
                    15.0,
                    20.0,
                    25.0,
                    30.0,
                    35.0,
                    40.0,
                    55.0,
                    80.0,
                    115.0,
                ):
                    if sep == 0.0 and (action != "fourier" or theta != angles[0]):
                        continue
                    pa = np.deg2rad(theta + 13 * j)
                    offset = sep * np.array([np.sin(pa), np.cos(pa)])
                    synth = [
                        render(it, offset, 0.8, 17000.0, rng, action) for it in group
                    ]
                    t = primary(synth, psf, sep > 55, color=float(star == "P330E"))
                    actual = np.array([t["e"], t["nort"]])
                    flip = np.dot(offset, actual) < 0
                    error = actual * (-1.0 if flip else 1.0) - offset
                    delta = (t["pa"] - np.rad2deg(pa) + 90.0) % 180.0 - 90.0
                    rows.append(
                        dict(
                            star=star,
                            fold=j,
                            method=action,
                            angle=np.rad2deg(pa),
                            truth=sep,
                            flip=flip,
                            delta=delta,
                            de=error[0],
                            dn=error[1],
                            dr=t["sep"] - sep,
                            err=np.linalg.norm(error),
                            **t,
                        )
                    )
        pd.DataFrame(rows).to_csv(base / (tag + ".csv"), index=False)
    u = pd.DataFrame(rows)
    print(
        u.groupby("truth")
        .agg(
            n=("score", "size"),
            sep=("sep", "median"),
            worst=("err", "max"),
            p50=("err", "median"),
            lo=("score", "min"),
            hi=("score", "max"),
            mid=("score", "median"),
        )
        .round(2)
        .to_string()
    )


if __name__ == "__main__":
    controls(
        sys.argv[1],
        sys.argv[2],
        "more" in sys.argv,
        4 if "axis" in sys.argv else 3 if "color" in sys.argv else 2,
    )
