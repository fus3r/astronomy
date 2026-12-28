"""Exact check of the Gaia motion inequalities using only the standard library.
The rational design is rounded to 11 decimal places. The comparison to FITS,
construction of that design, and the response and noise model are external.
"""

import csv
from fractions import Fraction as F
import json
from pathlib import Path
from math import sqrt

D = Path("epoch")
Y = 10**11
cases = {"long": (F(14, 100), F(1, 2), 35), "cross": (F(-405, 1000), F(5, 100), 30)}
models = {
    "motion": (5, F(90, 100), F(115, 100)),
    "curved": (7, F(90, 100), F(115, 100)),
    "wide": (5, F(80, 100), F(125, 100)),
    "near": (5, F(95, 100), F(108, 100)),
}


def read(name):
    with (D / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def rnd(x):
    return round(F(x) * Y)


def setup():
    q = read("motion")
    u = read("weights")
    v = read("object-scores")
    design = []
    for r in q:
        x = F(r["nx"])
        y = F(r["ny"])
        t = F(r["dt"])
        a = [x, y, x * t, y * t, F(r["dp"]), x * t * t / 2, y * t * t / 2]
        design.append(
            dict(
                tid=int(r["tid"]),
                fov=int(r["fov"]),
                X=[rnd(j) for j in a],
                r=rnd(r["res"]),
            )
        )
    assert len(design) == len({r["tid"] for r in design}) == 54
    out = []
    for s in v:
        tag = s["hypothesis"]
        name = s["kind"]
        w = {
            int(t["tid"]): rnd(t["w"])
            for t in u
            if t["hypothesis"] == tag and t["kind"] == name
        }
        assert len(w) == len(design)
        a = [w[r["tid"]] for r in design]
        for k in [1, 2]:
            sel = [j for j, t in enumerate(design) if t["fov"] == k]
            error = sum(a[j] for j in sel)
            assert abs(error) < 2000
            a[max(sel, key=lambda i: abs(a[i]))] -= error
        out.append(dict(hypothesis=tag, kind=name, c=rnd(s["modifier"]), w=a))
    return dict(scale=Y, data=design, bounds=out)


def ldl(A):
    B = [row.copy() for row in A]
    d = len(B)
    assert all(B[i][j] == B[j][i] for i in range(d) for j in range(d))
    diag = []
    for k in range(d):
        x = B[k][k]
        assert x > 0
        diag.append(x)
        for i in range(k + 1, d):
            for j in range(k + 1, d):
                B[i][j] -= B[i][k] * B[k][j] / x
    return diag


def check(data, s):
    n = len(data)
    a = s["hypothesis"]
    k = s["kind"]
    d, l, h = models[k]
    b, t, separation = cases[a]
    m = F(s["c"], Y)
    assert m >= 0
    w = [F(z, Y) for z in s["w"]]
    assert len(w) == n
    for j in [1, 2]:
        assert sum(v for r, v in zip(data, w) if r["fov"] == j) == 0
    H = [[F(0) for _ in range(d)] for _ in range(d)]
    H[0][0] = m * b * t - 1
    H[1][1] = m - 1
    H[0][1] = H[1][0] = -m * (b + t) / 2
    for v, z in zip(w, data):
        r = min(l * v, h * v) / Y**2
        for i in range(d):
            for j in range(d):
                H[i][j] += r * z["X"][i] * z["X"][j]
    diag = ldl(H)
    value = sum(v * F(r["r"], Y) for r, v in zip(data, w))
    E = F(4, 25) * separation**2
    gap = E - value
    assert gap > 0
    wt = sum(map(abs, w))
    norm2 = sum(z * z for z in w)
    maxlo = int(gap * 100 / wt)
    rmslo = int(sqrt(float(gap**2 * 10000 / (n * norm2))))
    assert maxlo * wt <= gap * 100 and norm2 * n * rmslo**2 <= gap**2 * 10000
    assert value < 0 and gap > 250
    return dict(
        hypothesis=a,
        kind=k,
        value=float(value),
        minimum=float(E),
        gap=float(gap),
        modifier=float(m),
        pivotMin=float(min(diag)),
        l1=float(wt),
        l2=sqrt(float(norm2)),
        maxAtLeast=maxlo / 100.0,
        rmsAtLeast=rmslo / 100.0,
    )


def verify(q):
    assert q["scale"] == Y
    result = [check(q["data"], u) for u in q["bounds"]]
    assert len(result) == 8 and {(v["hypothesis"], v["kind"]) for v in result} == {
        (i, j) for i in cases for j in models
    }
    return result


def run(save=False):
    v = setup()
    f = D / "motion.json"
    if save:
        f.write_text(json.dumps(v, indent=2) + "\n")
    assert json.loads(f.read_text()) == v
    s = verify(v)
    for x in s:
        print(
            x["hypothesis"],
            x["kind"],
            "contrast %.3f predicted >= %.2f discrepancy >= %.2f max >= %.2f rms >= %.2f"
            % tuple(
                x[k] for k in ["value", "minimum", "gap", "maxAtLeast", "rmsAtLeast"]
            ),
        )
    if save:
        with (D / "bounds.csv").open("w", newline="") as h:
            a = csv.DictWriter(h, fieldnames=s[0].keys())
            a.writeheader()
            a.writerows(s)
    else:
        for i, j in zip(s, read("bounds"), strict=True):
            for k, x in i.items():
                if isinstance(x, str):
                    assert j[k] == x
                else:
                    assert abs(float(j[k]) - x) < 1.0e-9


if __name__ == "__main__":
    import sys

    run("--write" in sys.argv)
