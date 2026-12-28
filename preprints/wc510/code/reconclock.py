"""Integrate independent per-station clock offsets by Gauss-Hermite quadrature."""

from reconis import *
from scipy.special import roots_hermitenorm


def outside(d):
    rows = []
    for site, s in d.groupby("site"):
        t = s[(s.time < -340.0) | (s.time > -100.0)]
        e = (t.flux.values - 1.0) / t.err.values
        near = np.diff(t.time) < 2.5
        rows.append(
            dict(
                site=site,
                n=len(s),
                outside=len(t),
                mean=e.mean(),
                rms=np.sqrt(np.mean(e**2)),
                median_spacing=np.median(np.diff(t.time)),
                lag=np.corrcoef(e[:-1][near], e[1:][near])[0, 1],
            )
        )
    pd.DataFrame(rows).to_csv(root / "scatter.csv", index=False)


class Clocks:
    def __init__(self, d, scale, num):
        x, w = roots_hermitenorm(num)
        self.w = np.log(w / w.sum())
        self.variants = [
            Scores(d.assign(x=d.x + d.vx * dt, y=d.y + d.vy * dt)) for dt in x * scale
        ]

    def __call__(self, y, code):
        z = model(y, code)
        v = self.variants[0].raw(z, True) + self.w[0]
        for c, h in zip(self.variants[1:], self.w[1:]):
            v = np.logaddexp(v, c.raw(z, True) + h)
        return v.sum(axis=1)


def runclock():
    d = load()
    outside(d)
    row = []
    for scale, num in [(0.0, 1), (0.1, 5), (0.5, 9), (0.5, 19)]:
        obj = Clocks(d, scale, num)
        for j, code in enumerate(orders):
            b = measure("circle", code, obj, 12, 41937 + j)
            q = b[b["mode"] == "free"]
            z = q.logz.to_numpy()
            w = np.exp(z - z.max())
            row.append(
                dict(
                    scale=scale,
                    nquad=num,
                    model=code,
                    logz=np.log(w.mean()) + z.max(),
                    se=w.std(ddof=1) / np.sqrt(len(w)) / w.mean(),
                    ess=w.sum() ** 2 / np.sum(w * w / q.ess),
                    maxweight=np.max(q.maxw * w) / w.sum(),
                )
            )
        r = pd.DataFrame(row)
        r.to_csv(root / "clocks.csv", index=False)
        print(r.tail(6).round(5).to_string(index=False), flush=True)


if __name__ == "__main__":
    runclock()
