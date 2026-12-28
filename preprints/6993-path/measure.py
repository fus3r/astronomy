"""Reconstruct direction and surface-brightness checks from the public ZTF analysis."""

from collections import defaultdict
from math import fsum, sqrt

from audit import equal, one, require, table

REGIONS = {"pooled": ("2to4", 2, 4), "inner": ("2m", 2, 3), "outer": ("3m", 3, 4)}


def controls(rows, column):
    offsets = {float(x["off"]) for x in rows}
    require(
        len(rows) == len(offsets) == 24 and 0 not in offsets,
        "24 unique shifted controls",
    )
    return sorted([float(x["off"]), float(x[column])] for x in rows)


def interval(target, values, n=5000, label=""):
    """Match the original date bootstrap using independently assembled inputs."""
    import numpy as np

    m = len(values)
    draws = np.random.default_rng(20261227).multinomial(m, np.ones(m) / m, size=n)
    stats = draws @ np.asarray(values)
    if stats.ndim == 2:
        stats = stats[:, 0] / stats[:, 1]
    lo, hi = np.percentile(stats, [2.5, 97.5])
    equal(lo, target[label + "lo"])
    equal(hi, target[label + "hi"])


def direction(intervals, comparator="kick"):
    paired = [r for r in table("bj4", "choiceztfpaired.csv") if r["region"] == "all"]
    dates = table("bj4", "choiceztfdays.csv")

    def contrast(first, second):
        def match(row):
            return row["first"] == first and row["second"] == second

        q = one(r for r in paired if match(r) and r["case"] == "base")
        nights = {
            r["night"]: float(r["h1"]) - float(r["h0"]) for r in dates if match(r)
        }
        if intervals:
            interval(q, [nights[t] for t in sorted(nights)], n=8000, label="D")
        value = fsum(nights.values())
        equal(value, q["D"])
        equal(value - max(nights.values()), q["minusmin"])
        equal(value - min(nights.values()), q["minusmax"])
        equal(len(nights), q["dates"])
        equal(sum(v > 0 for v in nights.values()), q["positive"])
        return dict(
            difference=value,
            low=float(q["Dlo"]),
            high=float(q["Dhi"]),
            dates=len(nights),
            positive=int(q["positive"]),
            exposures=int(q["cores"]),
            drop_min=value - max(nights.values()),
            nights=nights,
        )

    # Orient both planned contrasts so a positive value favors lag.
    first, second, sign = (
        ("kick", "lag", 1) if comparator == "kick" else ("lag", "square", -1)
    )
    trial = contrast(first, second)
    if sign > 0:
        trial["alternative"] = contrast("lag", "fast")
    else:
        trial["difference"] *= -1
        trial["low"], trial["high"] = -trial["high"], -trial["low"]
        trial["nights"] = {t: -v for t, v in trial["nights"].items()}
        trial["positive"] = sum(x > 0 for x in trial["nights"].values())
        trial["drop_min"] = trial["difference"] - max(trial["nights"].values())
    changes = {
        r["case"]: sign * float(r["D"])
        for r in paired
        if r["first"] == first and r["second"] == second and r["case"] != "base"
    }
    require(len(changes) == 7, "seven reduction variants")
    displaced = [
        r
        for r in table("bj4", "choiceztfinject.csv")
        if r["case"] == "base"
        and r["first"] == first
        and r["second"] == second
        and r["region"] == "all"
    ]

    def maximum(injection, intensity):
        rows = [
            r
            for r in displaced
            if r["inject"] == injection and float(r["amp"]) == intensity
        ]
        return max(sign * v for _, v in controls(rows, "D"))

    return dict(
        test="Direction",
        **trial,
        variants=changes,
        variant_min=min(changes.values()),
        blank_max=maximum("sky", 0),
        injection_max=maximum(comparator, 0.4),
    )


def check_group(rows, target, score, omit, intervals):
    """Independently pool daily sums or individual sky segments by night."""
    daily = defaultdict(lambda: [0.0, 0.0])
    for row in rows:
        day = daily[row["night"]]
        day[0] += float(row["num"])
        day[1] += float(row["den"])
    value = fsum(x for x, _ in daily.values())
    weight = fsum(y for _, y in daily.values())
    equal(sum(int(r["n"]) for r in rows) if score == "S" else len(rows), target["n"])
    equal(len(daily), target["dates"])
    equal(sum(x > 0 for x, _ in daily.values()), target["positive"])
    equal(value / sqrt(weight), target[score])
    equal(value / weight, target["amp"])
    if target[omit]:
        equal(min((value - x) / (weight - y) for x, y in daily.values()), target[omit])
        if intervals:
            interval(target, [daily[t] for t in sorted(daily)])


def measurements(intervals=False):
    yield "path", direction(intervals)
    yield "square", direction(intervals, "square")
    planned = [
        r
        for r in table("bj4", "choiceztfflux.csv")
        if r["model"] == "lag" and r["case"] == "base"
    ]
    flanks = [r for r in table("bj4", "flanksztf.csv") if r["track"] == "lag"]
    segments = defaultdict(list)
    for r in table("bj4", "profile.csv.gz"):
        for region in ("2to4", r["zone"] + "m"):
            segments[region, "profile", float(r["off"])].append(r)
    for r in table("bj4", "flanksztfraw.csv.gz"):
        if r["track"] != "lag":
            continue
        for region, lower, upper in REGIONS.values():
            if lower * 1e6 <= float(r["kmlo"]) < upper * 1e6:
                segments[region, r["scheme"], float(r["off"])].append(r)

    for label, (region, _, _) in REGIONS.items():
        for method in ["profile", "local", "narrow", "broad"]:
            if method == "profile":
                group = [r for r in planned if r["region"] == region]
                score, omit = "S", "minusmin"
            else:
                group = [
                    r for r in flanks if r["region"] == region and r["scheme"] == method
                ]
                score, omit = "score", "omitmin"
            for r in group:
                check_group(
                    segments[region, method, float(r["off"])], r, score, omit, intervals
                )
            main = one(r for r in group if float(r["off"]) == 0)
            sky = [r for r in group if float(r["off"]) != 0]
            shifted = controls(sky, score) if method in {"profile", "local"} else []
            yield (
                f"{label}/{method}",
                dict(
                    test="Light",
                    low=float(main["lo"]),
                    high=float(main["hi"]),
                    amplitude=float(main["amp"]),
                    score=float(main[score]),
                    drop_min=float(main[omit]),
                    dates=int(main["dates"]),
                    positive=int(main["positive"]),
                    exposures=int(main["cores"]),
                    blanks=shifted,
                    blank_max=max((v for _, v in shifted), default=None),
                ),
            )
