"""Recreate the 11 signal maps from public HST calibrated exposures and saved centers."""
import argparse
import csv
import os
from pathlib import Path
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="directory for the downloaded ranges and new maps")
    parser.add_argument("--offline", action="store_true", help="use only previously cached FITS byte ranges")
    parser.add_argument("--visit", help="one of the visit IDs in data/exposures.csv (default all)")
    args = parser.parse_args()
    if args.offline:
        os.environ["REQUIRE_CACHED_331P"] = "1"
    with (DATA / "exposures.csv").open() as f:
        exposures = list(csv.DictReader(f))
    visits = sorted({row["visit"] for row in exposures})
    if args.visit:
        if args.visit not in visits:
            parser.error(f"unknown visit {args.visit}")
        visits = [args.visit]
    args.work.mkdir(exist_ok=True, parents=True)
    os.chdir(args.work)
    sys.path.insert(0, str(HERE / "code"))
    import gibseek
    import gibstrip

    for name in ("per-frame.csv", "exposures.csv"):
        shutil.copyfile(DATA / name, gibseek.root / name)
    # The July test was run before release. It can now be replayed.
    gibseek.CLOSED = ()
    for v in visits:
        gibstrip.run([v])
        ids = {x["obs_id"] for x in exposures if x["visit"] == v}
        actual = set(gibseek.load(v).obs_id)
        if actual != ids:
            raise RuntimeError(f"{v} missing or unexpected exposures: {actual ^ ids}")
        peaks, n, _ = gibseek.visit(v)
        peaks.to_csv(gibseek.root / f"seek-peaks-{v}.csv", index=False)
        name = f"seek-{v}.npz"
        with np.load(DATA / "maps" / name) as old, np.load(gibseek.root / name) as new:
            for field in ("s0", "L", "u"):
                np.testing.assert_allclose(old[field], new[field], rtol=1e-7)
            # Scores in the release were rounded to half precision for distribution.
            z = old["z"].astype(float)
            y = new["z"].astype(float)
            np.testing.assert_allclose(z, y, rtol=.0005, atol=1e-6, equal_nan=True)
            print(v, n, "exposures, max absolute score difference", np.nanmax(abs(y - z)), flush=True)
    print("Map comparison passed")


if __name__ == "__main__":
    main()
