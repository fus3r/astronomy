"""Additional near-resonance solutions for the quadrupole stress test."""

from wcshape import *
from itertools import product


def grid(code):
    d = pd.read_csv(root / f"final6-{code}-groups.csv")
    d = d[(d.circ == 0) & (d.loss < 64.0)].sort_values("loss").reset_index(drop=True)
    t, pr, y = matrix(code)
    rows = []
    for Q in (
        0.0,
        25.0,
        50.0,
        100.0,
        200.0,
        300.0,
        400.0,
        500.0,
        600.0,
        800.0,
        1000.0,
        1250.0,
        1500.0,
        1750.0,
        2000.0,
    ):
        winner = dict()
        for i, (r, x) in enumerate(zip(d.itertuples(index=False), start(d))):
            z = t, pr, target(y, r.swap)
            if x[0] < 75 or r.ecc < 0.25:
                seeds = [(0.0, 0.0)]
            elif i < 6 or abs(r.period - 6.397) < 0.01:
                seeds = product(
                    [0.0, -0.23, -0.115, -0.06, 0.06, 0.115, 0.23], [-0.6, 0.0, 0.6]
                )
            elif i < 16:
                seeds = product([0.0, -0.11, 0.11], [0.0])
            else:
                seeds = [(0.0, 0.0)]
            for df, dl in seeds:
                init = x.copy()
                init[0] += df
                init[4] += dl
                xx, row = solve(z, init, Q)
                if not row["admissible"]:
                    continue
                k = (
                    int(r.swap),
                    round(float(row["f"]) * 6.0),
                    round(float(row["e"]) * 30.0),
                    round(float(row["east12"]) * 0.2),
                )
                if k not in winner or winner[k]["loss"] > row["loss"]:
                    winner[k] = dict(
                        code=code, Q=Q, index=i, swap=r.swap, df=df, dl=dl, **row
                    )
        batch = sorted(winner.values(), key=lambda x: x["loss"])
        rows.extend(batch)
        top = [x for x in batch if abs(x["azimuth"] - 6.397) < 0.15]
        print(
            code,
            Q,
            len(batch),
            round(batch[0]["loss"], 3),
            round(batch[0]["azimuth"], 4),
            "short",
            round(top[0]["loss"], 3) if top else "-",
            flush=True,
        )
    pd.DataFrame(rows).to_csv(root / (code + "-shape.csv"), index=False)


if __name__ == "__main__":
    for code in sys.argv[1:]:
        grid(code)
