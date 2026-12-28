from twinepsf import *


def shape(p, t):
    v, s, q = p
    row = {}
    x = I - t.dx
    y = J - t.dy
    r = x * x + y * y
    for i, w in enumerate([1.0, 1.4, 1.9, 2.7, 3.8]):
        a = v * np.exp(-r / (2 * w**2))
        flux = a.sum()
        xx = (a * x * x).sum() / flux
        yy = (a * y * y).sum() / flux
        xy = (a * x * y).sum() / flux
        row.update({"m" + str(i): xx + yy, "p" + str(i): xx - yy, "q" + str(i): 2 * xy})
    return row


def shapes(name):
    t, p = inputdata(name)
    d = t[accepted(t)]
    return pd.concat(
        [
            d.reset_index(drop=True),
            pd.DataFrame([shape(p[r.Index], r) for r in d.itertuples()]),
        ],
        axis=1,
    )


if __name__ == "__main__":
    d = shapes(sys.argv[1])
    print(
        d[["obs_id", "star", "dx", "dy", "c1", "p1", "q1", "p3", "q3", "m3"]]
        .sort_values("p1")
        .round(3)
        .to_string(index=False)
    )
    print(
        d[
            [
                "p0",
                "p1",
                "p2",
                "p3",
                "p4",
                "q0",
                "q1",
                "q2",
                "q3",
                "q4",
                "c1",
                "c3",
                "m1",
                "m3",
            ]
        ]
        .corr()[["p1", "q1", "c1", "m1"]]
        .round(2)
        .to_string()
    )
