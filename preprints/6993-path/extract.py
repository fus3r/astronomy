"""Extract the sufficient projections from the original ZTF image analysis."""

import argparse
import csv
import gzip
import hashlib
from collections import defaultdict
from io import StringIO
from math import fsum
from pathlib import Path

HERE = Path(__file__).resolve().parent


def segments(source):
    """The only function that needs the external archive and NumPy."""
    import numpy as np

    for line in (HERE / "intermediates.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((source / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"{name} differs from the original image analysis")
    with (source / "pathsztf.csv").open() as f:
        paths = list(csv.DictReader(f))
    with np.load(source / "choiceztf.npz") as matrix:
        s, w, cover, rho, b = (matrix[name] for name in ("s", "w", "cover", "rho", "b"))

    # Indices in arcmeasure.names and arcmeasure.pairs. Lag has index 3.
    competitors = [("kick", 0, 0), ("square", 2, 4)]
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    header = "row tag kmlo beta case off s_lag w_lag".split()
    for name, _, _ in competitors:
        header.extend([f"s_{name}", f"w_{name}", f"add_lag_{name}", f"add_{name}"])
    writer.writerow(header)
    with (source / "choiceztf.csv").open() as f:
        for i, record in enumerate(csv.DictReader(f)):
            path = paths[int(record["row"])]
            km, beta = float(path["kmlo"]), float(path["beta"])
            case, off = record["case"], int(float(record["off"]))
            if not (0.012 <= beta < 0.19 and cover[i, 3] > 0.30):
                continue
            use = case == "base" and 2e6 <= km < 4e6
            fields = [
                record["row"],
                path["tag"],
                path["kmlo"],
                path["beta"],
                case,
                off,
                s[i, 3],
                w[i, 3],
            ]
            for _, index, col in competitors:
                if (
                    beta >= 0.112
                    or cover[i, index] <= 0.30
                    or abs(rho[i, col]) >= 1.000001
                ):
                    fields.extend([""] * 4)
                    continue
                use = True
                fields.extend([s[i, index], w[i, index]])
                fields.extend([b[i, 3, index], b[i, index, index]] if off else ["", ""])
            if use:
                writer.writerow(fields)
    return out.getvalue()


def daily(records, observations):
    """Rebuild the date-level evidence with standard Python from projections."""
    nights = {r["tag"]: r["night"] for r in observations if r["result"] == "ok"}
    sums = defaultdict(lambda: [0, 0.0, 0.0])
    paired = defaultdict(list)
    tags = set()
    for record in records:
        km, night = float(record["kmlo"]), nights[record["tag"]]
        case, off = record["case"], int(record["off"])
        s, w = float(record["s_lag"]), float(record["w_lag"])
        if case == "base" and 2e6 <= km < 4e6:
            day = sums[int(km // 1e6), off, night]
            day[0] += 1
            day[1] += w * s
            day[2] += w * w
        for name in ("kick", "square"):
            if not record["s_" + name]:
                continue
            u = float(record["s_" + name])
            p = 0.5 * (w + float(record["w_" + name]))
            diff = p * (s - u)
            if not off:
                paired[name, case, 0, night].append(diff)
                if case == "base":
                    tags.add((name, record["tag"]))
            else:
                paired[name, "sky", off, night].append(diff)
                right = s + 0.4 * float(record["add_lag_" + name])
                left = u + 0.4 * float(record["add_" + name])
                paired[name, "injected", off, night].append(p * (right - left))
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["zone", "off", "night", "n", "num", "den"])
    for key in sorted(sums):
        writer.writerow([*key, *sums[key]])
    yield "profile.csv.gz", out.getvalue()
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["comparator", "case", "off", "night", "n", "D"])
    for key, terms in sorted(paired.items()):
        writer.writerow([*key, len(terms), repr(fsum(terms))])
    yield "direction.csv.gz", out.getvalue()
    yield (
        "direction-tags.csv",
        "comparator,tag\n" + "\n".join(",".join(t) for t in sorted(tags)) + "\n",
    )


def verify(name, text, write=False):
    path = HERE / "data" / name
    packed = name.endswith(".gz")
    data = text.encode()
    if write:
        path.write_bytes(gzip.compress(data, mtime=0) if packed else data)
    got = path.read_bytes()
    if (gzip.decompress(got) if packed else got) != data:
        raise ValueError(f"Recomputed projection differs from {name}")


def verify_daily(write=False):
    with (
        gzip.open(HERE / "data" / "segments.csv.gz", "rt") as source,
        (HERE / "data" / "observations.csv").open() as obs,
    ):
        for name, text in daily(csv.DictReader(source), csv.DictReader(obs)):
            verify(name, text, write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "replay", type=Path, help="Directory matching intermediates.sha256"
    )
    parser.add_argument(
        "--write", action="store_true", help="Rebuild the segment and daily evidence"
    )
    args = parser.parse_args()
    verify("segments.csv.gz", segments(args.replay), args.write)
    verify_daily(args.write)
    print("Verified the segment and daily projections against the image analysis.")
