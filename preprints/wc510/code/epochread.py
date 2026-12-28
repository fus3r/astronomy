"""Decode Gaia DR4 one-dimensional astrometric windows using the epoch_image data model."""

from epochget import *


def opened(name):
    with ZipFile(D / (name + ".zip")) as z:
        for fn in z.namelist():
            if not fn.endswith(".fits"):
                continue
            with fits.open(io.BytesIO(z.read(fn)), memmap=False) as h:
                yield int(fn.split("_")[-1].split(".")[0]), h[1].data


def windows(source, tab):
    for u in tab:
        if u["g_class"] != 2:
            continue
        tid = int(u["transit_id"])
        row = int(u["ccd_row"])
        assert row == ((tid >> 12) & 7)
        fov = 1 + ((tid >> 15) & 3)
        sec = ((tid >> 17) & 0x000003FFFFFFFFFF) * 0.0002048
        ac = tid & 4095
        a = np.asarray(u["af19_samples"], float)
        n = np.array(u["n_samp_al"], int)
        if len(n) != 10 or not (n[1] == 12 and (n[2:9] == 18).all()):
            continue
        if not (np.asarray(u["n_samp_ac"][1:9]) == 1).all():
            continue
        # The FITS array can be shorter than the sum of the documented sizes.
        # Only take entire, reported windows in the actual file.
        for j in range(2, 10):
            if (j == 9 and row == 4) or n[j] != 18:
                continue
            i = 12 + (j - 2) * 18
            y = a[i : i + 18]
            if len(y) != 18 or not np.isfinite(y).all():
                continue
            theta = float(u["scan_pos_angle"][j])
            pitch = float(u["sample_size_al"][j])
            if not np.isfinite(theta) or not abs(pitch - 58.9) < 0.1:
                continue
            meta = (
                source,
                tid,
                sec,
                fov,
                row,
                ac,
                j,
                theta,
                pitch,
                float(u["sample_pos_al"][j]),
                int(u["ccd_proc_flags"][j]),
                int(u["gates"][j]),
                float(u["background"][j]),
            )
            yield meta, y


def read(name, force=False):
    p = D / (name + ".npz")
    a = D / (name + ".csv")
    if p.exists() and not force:
        return
    tags = []
    pixels = []
    for source, tab in opened(name):
        for row, y in windows(source, tab):
            tags.append(row)
            pixels.append(y)
    d = pd.DataFrame(
        tags,
        columns="source_id tid sec fov row ac ccd theta pitch start flags gate sky".split(),
    )
    assert len(d) > 0 and not d.duplicated(["tid", "ccd"]).any()
    z = np.array(pixels, dtype="float64")
    print(name, d.source_id.nunique(), d.tid.nunique(), len(d), flush=True)
    d.to_csv(a, index=False)
    np.savez_compressed(p, y=z)


def freq(d, y, j, k):
    n = y.shape[1]
    assert n == 18
    phi = -2j * np.pi * np.arange(n) / n
    a, b = np.exp(phi * j), np.exp(phi * k)
    s = y @ a
    t = y @ b
    u = 2.0 * (d.pitch.to_numpy() * n / (2.0 * np.pi)) ** 2 / (k * k - j * j)
    s = np.where(abs(s) > 0.0, s, np.nan)
    t = np.where(abs(t) > 0.0, t, np.nan)
    w = u * np.log(abs(s) / abs(t))
    # Approximate Poisson plus read noise contribution for the raw windows.
    with np.errstate(invalid="ignore"):
        g = (a[None] / s[:, None] - b[None] / t[:, None]).real
    se = u * np.sqrt(np.sum((np.maximum(y, 0.0) + 36.0) * g * g, axis=1))
    return w, se


def measure(d, y):
    df = d.copy()
    F = np.fft.rfft(y, axis=1)
    c = (-np.angle(F[:, 1]) * 18.0 / (2.0 * np.pi)) % 18.0
    df["center"] = c
    df["phase"] = c % 1.0
    df["centroid"] = d.start + c * d.pitch
    df["flux"] = abs(F[:, 1])
    df["peak"] = y.max(axis=1) - np.median(y[:, [0, 1, -1, -2]], axis=1)
    df["wing"] = np.median(y[:, [0, 1, -1, -2]], axis=1)
    for i, j in [(1, 3), (1, 2), (1, 4), (2, 4), (2, 5)]:
        df[f"w{i}{j}"], df[f"s{i}{j}"] = freq(d, y, i, j)
    return df


def dataset(names):
    f = []
    xs = []
    for name in names:
        read(name)
        d = pd.read_csv(D / (name + ".csv"), float_precision="round_trip")
        y = np.load(D / (name + ".npz"))["y"]
        f.append(d)
        xs.append(y)
    return pd.concat(f, ignore_index=True), np.vstack(xs)


def controls():
    return [p.stem for p in sorted(D.glob("stars*.zip"))]
