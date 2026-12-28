"""Post-selection diagnostics. Run through replay.py in the manuscript directory."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import sys
import numpy as np
import pandas as pd

import gibchain
import gibsix
from gibletters import S15, S17, S18
from gibseek import root


def positions(keys, table):
    return {v: x[0] for k in keys for v, x in table[k].items()}


def error(a, b):
    # Same errors as gibletters.py for the observed *and* shifted data.
    return .020 if a == "E" or b == "K" else .012


def omit_seasons(fit, table):
    """Refit without each season, then rank the omitted source by angular RMS."""
    years = {"15": S15, "17": S17, "18": S18}
    records = []
    data = pd.read_csv(root / "letters.csv")
    for row in data[data.red < 2].itertuples():
        chain = dict(zip(years, (row.l15, row.l17, row.l18)))
        for y in years:
            obs = positions([(k, v) for k, v in chain.items() if k != y], table)
            # Do not let a withheld E or K choose the error on the retained peaks.
            sig = .020 if any(v in ("E", "K") for k, v in chain.items() if k != y) else .012
            model = gibchain.fit(fit, obs, sig=sig)
            distances = {}
            for name in years[y]:
                others = positions([(y, name)], table)
                offsets = [model["pred"][fit.V.index(v)] - xy for v, xy in others.items()]
                distances[name] = np.mean(np.sum(np.square(offsets), axis=1)) ** .5
            order = sorted(distances, key=distances.get)
            records.append(dict(chain="-".join(chain.values()), season="20"+y,
                                source=chain[y], rms_arcsec=distances[chain[y]],
                                nearest=order[0], rank=order.index(chain[y])+1,
                                pool=len(order)))
    out = pd.DataFrame(records)
    out.to_csv(root / "omit-season.csv", index=False, float_format="%.6f")
    print(out.round(3).to_string(index=False))


def init():
    global fit, table, axis, normal
    peaks, fit, table = gibsix.setup()
    length = peaks[peaks.visit == "icxa01"].L.iloc[0]
    frames = pd.read_csv(root / "per-frame.csv")
    frames = frames[(frames.visit == "icxa01") & (frames.model == "direct") & (frames.which == "full")]
    axis = frames[["Ae", "An"]].mean().to_numpy() / length
    normal = np.array([-axis[1], axis[0]])


def count(seed):
    rng = np.random.default_rng(seed)
    early = {}
    for a in S15:
        x = table["15", a]["icxa01"][0]
        along = x @ axis + rng.uniform(.3, 3.) * rng.choice([-1, 1])
        across = (x @ normal) * rng.choice([-1, 1])
        early[a] = along * axis + across * normal
    hits = []
    for a, b, c in product(S15, S17, S18):
        obs = {"icxa01": early[a]} | positions([("17", b), ("18", c)], table)
        z = gibchain.fit(fit, obs, sig=error(a, b))
        score = z["chi2"] / (2 * len(obs) - 4)
        if score < 2:
            hits.append((score, a, b, c))
    # Greedy, as in gibsix.py. The second count does not require disjointness.
    kept = []
    for _, a, b, c in sorted(hits):
        if all(a != i and b != j and c != k for i, j, k in kept):
            kept.append((a, b, c))
    return len(kept), len(hits)


if __name__ == "__main__":
    init()
    omit_seasons(fit, table)
    if "--shifts" in sys.argv:
        with ProcessPoolExecutor(2, initializer=init) as pool:
            result = np.array(list(pool.map(count, range(1000, 1200), chunksize=4)))
        np.savetxt(root / "shifted-links.txt", result, fmt="%d")
        print("Mean and maximum disjoint counts", result[:, 0].mean(), result[:, 0].max())
