from twinorbit import *
from twinpredict import forecast


def verify(label, src):
    t = geom(pd.read_csv(base / (src + ".csv")))
    d = pd.read_csv(base / (label + "-visits.csv"))
    y = (
        np.array(d[["e", "n"]])[None]
        * np.column_stack(
            [np.where(t.swap & (1 << i), -1.0, 1.0) for i in range(len(d))]
        )[:, :, None]
    )
    got = calculate(t, d)
    deltas = np.abs(np.sum((got - y) ** 2, axis=(1, 2)) - t.loss.to_numpy())
    _, _, _, a, b = elements(t)
    n = np.linalg.norm(a, axis=1)
    err = np.max(abs(np.sum(a * b, axis=1) / n**2))
    size = np.max(abs(np.linalg.norm(b, axis=1) / n - 1))
    print(
        "solutions", len(t), "loss discrepancy", deltas.max(), "dot", err, "scale", size
    )
    assert np.max(deltas) < 1e-5 and err < 1e-8 and size < 1e-8
    return t


def unique(t):
    t = t.sort_values("loss")
    return t.assign(
        zone=np.sign(t.az),
        cycles=np.floor(t.freq * 5 + 0.5),
        span=np.floor(t.ecc * 5 + 0.5),
        i=np.floor(t.incl * 2.0 + 0.5),
    ).drop_duplicates(["swap", "circ", "zone", "cycles", "span", "i"])


def matches(label, src):
    t = verify(label, src)
    keep = (t.mass >= 1.12) & (t.mass <= 15.68) & (t.rp >= 170.0)
    s = forecast(unique(t[keep]))
    print(
        s.groupby("swap")
        .first()[["loss", "period", "ecc", "mass", "sep5", "pa5", "sep18"]]
        .round(3)
        .to_string()
    )
    print(
        s[s.swap == 0][["loss", "period", "mass", "sep5", "pa5", "sep18"]]
        .head(6)
        .round(3)
        .to_string(index=False)
    )
    s.to_csv(base / (src + "-groups.csv"), index=False)


if __name__ == "__main__":
    matches(*sys.argv[1:3])
