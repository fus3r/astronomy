"""Verify the released data and recompute selected paper results with Python 3.10+."""
from collections import Counter
import csv
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise SystemExit(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def inputs():
    entries = (ROOT / "inputs.sha256").read_text().splitlines()
    for entry in entries:
        digest, name = entry.split("  ", 1)
        check(sha256((ROOT / name).read_bytes()).hexdigest() == digest, f"Data differ: {name}")
    print(f"Verified {len(entries)} input hashes")


def gibbs(data):
    fits = rows(data / "letters.csv")
    matches = [r for r in fits if float(r["chi2"]) / int(r["dof"]) < 2]
    check(len(fits) == 600 and len(matches) == 6, "Unexpected number of triples")
    for season in ("l15", "l17", "l18"):
        check(len({r[season] for r in matches}) == 6, f"Overlapping tracks in {season}")
    by_id = {r["fragment"]: r for r in rows(data / "test-july.csv")}
    scores = [float(by_id[k]["sn"]) for k in ("F1", "F3", "F4", "F5")]
    check(all(s > 3.4 for s in scores), "July primary prediction below the reported threshold")
    june = rows(data / "test-june.csv")
    passed = sum(float(r["sn"]) > 3.66 for r in june if r["fragment"].startswith("F"))
    omitted = rows(data / "omit-season.csv")
    missed = [r["season"] for r in omitted if int(r["rank"]) != 1]
    check(passed == 2 and len(omitted) == 18 and missed == ["2017"] * 3, "June or season results changed")
    shifts = [int(x.split()[0]) for x in (data / "shifted-links.txt").read_text().splitlines()]
    check((len(shifts), sum(shifts), max(shifts)) == (200, 36, 4), "Shifted associations differ")
    faint = rows(data / "group-july.csv")
    z = [float(r["z"]) for r in faint if r["name"].startswith("N") and r["z"]]
    check(len(z) == 10 and round(sum(z) / sqrt(len(z)), 2) == 3.14, "July group changed")
    peaks = json.loads((data / "final-null.json").read_text())
    check(len(peaks) == 60 and sum(v > 6 for run in peaks for v in run) == 21, "Shifted peaks differ")
    print("001  331P    6/600 tracks, 4/4 July predictions, 2/5 June, 15/18 nearest in season refits")

    keck = data.parent / "keck"
    tab = rows(keck / "comparison.csv")
    scored = [r for r in tab if r["group"] in ("control", "primary")]
    check(len(scored) == 5 and [r["track"] for r in scored if float(r["difference"]) <= .45]
          == ["B/C", "A", "F3"], "Conditional Keck matches differ")
    flux = {}
    for r in rows(keck / "photometry.csv"):
        if float(r["radius"]) == .12:
            key = (r["obs_id"], r["track"])
            flux.setdefault(key, {})[float(r["shift"])] = float(r["net_counts"])
    for track, n, result in [("F3", 150, .338), ("n7", 142, .062)]:
        ratios = []
        for (obs, name), values in flux.items():
            ref = flux.get((obs, "P"), {}).get(0)
            if name == track and ref and 0 in values and len(values) >= 3:
                sky = median(v for k, v in values.items() if k != 0)
                ratios.append(100 * (values[0] - sky) / ref)
        check(len(ratios) == n and round(median(ratios), 3) == result, f"Contrast changed for {track}")
    print("     Keck    1/3 conditional on orientation, Hubble contrasts verified for J and n7")

    late = data.parent / "hst2024"
    positions = [r for r in rows(late / "coverage.csv") if r["track"] == "F6"]
    check(len(positions) == 42 and min(float(r["margin"]) for r in positions) >= 150,
          "2024 F6 coverage changed")
    visits = [r for r in rows(late / "visits.csv") if r["track"] == "F6"]
    check([(int(r["usable"]), int(r["sites"])) for r in visits] == [(21, 21), (11, 20)]
          and visits[1]["valid"] == "False", "July mask outcome changed")
    det = [r for r in rows(late / "detector.csv") if r["track"] == "F6"]
    orbit = [sum(float(r["score"]) for r in det[i:i+7]) / sqrt(7) for i in range(0, 42, 7)]
    values = [sum(orbit[:4]) / 2, sum(orbit[4:]) / sqrt(2)]
    check(len(det) == 42 and min(orbit) > 0 and [round(x, 2) for x in values] == [3.05, 4.34],
          "2024 detector scores changed")
    earlier = [r for r in rows(late / "timeline.csv") if r["track"] == "F6"]
    check(len(earlier) == 13 and sum(r["used_in_fit"] == "True" for r in earlier) == 9
          and all(float(r["score"]) > 0 for r in earlier), "F6 visit results changed")
    grid = rows(late / "geometry-grid.csv")
    check(len(grid) == 625 and all(r["nearest"] == "K" for r in grid), "K refit check changed")
    print("     2024    inconclusive window test, 6 positive orbit scores, K nearest at 625/625 trial pairs")


def wc510(data):
    fifth = rows(data / "binary/reveal-ini4-status.csv")[0]
    sep, pa, gain, ds, dp = [float(fifth[k]) for k in ("sep", "pa", "score", "ds", "dp")]
    error = abs((pa - 287 + 90) % 180 - 90)
    check(15 <= sep <= 45 and error <= 20 and gain >= 25 and ds <= 15 and dp <= 25, "Fifth visit failed")
    periods = {r["model"]: float(r["period"]) for r in rows(data / "recon/modes-parameters.csv")
               if r["prior"] == "uniform"}
    check([round(periods[k], 2) for k in ("T5", "T3")] == [12.79, 6.40], "Period families changed")
    forecast = {(r["model"], r["visit"]): float(r["pa"]) for r in rows(data / "recon/blind.csv")}
    turns = [abs((forecast[k, "ifm612"] - forecast[k, "ifm606"] + 180) % 360 - 180)
             for k in ("T5", "T3")]
    check(list(map(round, turns)) == [175, 5], "September direction forecast changed")
    print(f"002  WC510   fifth visit {sep:.1f} mas at {pa:.1f} degrees, periods {periods['T5']:.2f} and {periods['T3']:.2f} days")


def gaia(data):
    catalog = rows(data / "catalog.csv")
    counts = Counter(r["status"] for r in catalog)
    check(len({r["source_id"] for r in catalog}) == len(catalog) == 2114, "Catalog size or ID changed")
    check(counts == dict(candidate=87, cleared=636, provisional=16, undecided=1373, conflict=1, unmeasured=1),
          f"Unexpected catalog counts: {counts}")
    kept = [r for r in rows(data / "keck.csv") if r["held_out"] == "True"]
    double = [float(r["blind_score"]) for r in kept if r["keck"] == "double"]
    single = [float(r["blind_score"]) for r in kept if r["keck"] == "single"]
    right = sum(a > b for a in double for b in single)
    check((len(kept), len(double), len(single), right) == (22, 14, 8, 111), "Keck comparison changed")
    print("003  Gaia    636 exclusions, 87 candidates, 1391 open, 111/112 comparisons among 22 stars")


def spin(data):
    changes = {(r["first"], r["last"]): int(r["centimag"]) / 100
               for r in rows(data / "changes.csv")}
    groups = {}
    for r in rows(data / "predictions.csv"):
        y = changes[(r["first"], r["last"])]
        advantage = abs(y - float(r["pro"])) - abs(y - float(r["retro"]))
        groups.setdefault((r["date"], r["site"], r["band"]), []).append(advantage)
    dates = {}
    for (date, _, _), values in groups.items():
        dates.setdefault(date, []).append(sum(values)/len(values))
    delta = [sum(v)/len(v) for v in dates.values()]
    check((len(changes), len(delta), sum(x > 0 for x in delta)) == (2600, 454, 286),
          "Unexpected MPC pairing or daily sign")
    mean = sum(delta)/len(delta)
    check(abs(mean - .0224827143) < 1e-9, "Unexpected MPC advantage")
    wise = [r for r in rows(data / "wispinvis.csv") if r["b"] == "1"]
    check(len(wise) == 18 and sum(float(r["retro"]) > float(r["pro"]) for r in wise) == 17,
          "Unexpected W1 visit count")
    print(f"004  Spin    {len(delta)} dates, {mean:.4f} mag advantage, 17/18 W1 visits and one tie")


def arm(data):
    table = rows(data / "omissions.csv")
    groups = rows(data / "pixel-groups.csv")
    durations = [float(r["seconds"]) for r in rows(data / "frames.csv")]
    check(len(durations) == 36 and sum(durations) == 430, "Unexpected exposures")
    for profiles, first, count in (("2", 16, 13916802008), ("45", 11, 389329652)):
        v = [r for r in table if r["profiles"] == profiles]
        check(next(int(r["omitted"]) for r in v if float(r["minimum"]) < 0) == first,
              "Sign reversal changed")
        check(sum(int(r["usable"]) for r in v[:first]) == count and
              all(r["usable"] == r["possible"] for r in v[:first]), "Missing subsets")
        witness = set(map(int, v[first]["witness"].split()))
        check(len(witness) == first, "Invalid deletion witness")
        for omissions, row in ((set(), v[0]), (witness, v[first])):
            totals = {}
            for r in groups:
                if r["profiles"] != profiles:
                    continue
                j, i, mask = int(r["pointing"]), int(r["index"]), int(r["mask"])
                t = 18*j+i
                terms = totals.setdefault((j, mask), [0., 0.])
                if t+1 not in omissions and mask & (1 << i):
                    terms[0] += float(r["weighted_rate"])*durations[t]
                    terms[1] += durations[t]
            value = sum(a/b for a, b in totals.values())
            check(abs(value-float(row["minimum"])) < 1e-10, "Exposure witness failed")
        print(f"005  Arm     {profiles} optical profiles, {count:,} omissions before first reversal at {first}")


def recurrence(data):
    frames = rows(data / "frames.csv")
    active = [float(r["nu"]) for r in frames if r["block"] == "active"]
    sample = [r for r in frames if r["band"] == "zr" and min(active) <= float(r["nu"]) <= max(active)]
    def amplitude(group):
        return sum(float(r["q"]) for r in group)/sum(float(r["m"]) for r in group)
    prev, now = ([r for r in sample if (r["block"] == "active") == new] for new in (False, True))
    check((len(frames), len(prev), len(now)) == (120, 32, 31), "Unexpected matched sample")
    observed = amplitude(prev)/amplitude(now)
    models = [r for r in rows(data / "models.csv") if r["sample"] == "r"]
    minimum = min(float(r["earlier"])/float(r["active"]) for r in models)
    check(len(models) == 270 and round(minimum, 5) == .12929 and round(observed, 5) == .01769,
          "Dust response ratios changed")
    drops = rows(data / "daily-drop.csv")
    floor = min(float(r["score"])-100*float(r["penalty"]) for r in drops)
    check(len(drops) == 41 and round(floor, 4) == 6.3826, "Daily contrast changed")
    print(f"006  Return  r ratio {observed:.4f}, 270 repeat models at least {minimum:.4f}, 41 omissions")


def outer_tail(data):
    import gzip
    from decimal import Decimal
    with gzip.open(data / "direction.csv.gz", "rt", encoding="utf-8") as f:
        daily = list(csv.DictReader(f))
    for label, nominal, family in (("kick", 23, 7), ("square", 11, 1)):
        sample = [r for r in daily if r["comparator"] == label]
        base = {r["night"]: Decimal(r["D"]) for r in sample if r["case"] == "base"}
        margins = {}
        for r in sample:
            value = Decimal(r["D"])
            if r["case"] in {"sky", "injected"}:
                value = base[r["night"]] - value
            margins.setdefault((r["case"], int(r["off"])), []).append(value)
        def radius(values):
            remaining = sum(values)
            for i, x in enumerate(sorted(values, reverse=True)):
                remaining -= x
                if remaining <= 0:
                    return i
        check(len(base) == 51 and len(margins) == 56 and radius(base.values()) == nominal
              and min(map(radius, margins.values())) == family, "Changed path comparison")
    pred = [r for r in rows(data / "forecast.csv")
            if r["day"] == "2027-02-02" and float(r["beta_L"]) == .065]
    check(len(pred) == 1 and round(float(pred[0]["F_minus_L"]), 2) == -1.13,
          "Changed path forecast")
    print("007  Path    51 dates, 112 signed comparisons, joint deletion limits 7 and 1")


def circular_cloud(data):
    from math import pi, erfc
    sample = [r for r in rows(data / "measurements.csv") if r["case"] == "base"]
    check(len(sample) == 36, "Expected 36 detector measurements")
    correction = erfc(2.4/(sqrt(2)*.8))/(2*pi*.06771353169191358*2.4)
    margins = []
    total = norm = relaxed = 0.
    for r in sample:
        w, t = float(r["lam"]), float(r["seconds"])**2
        value = w*float(r["level0"])-float(r["level1"])+(1-w)*float(r["level2"])
        response = .8*(float(r["bound0"])-correction)
        total += t*value
        norm += t*response
        relaxed += t*float(r["bound5"])
        margins.append(t*(75*response-value))
    rank = sorted(margins)
    check(sum(rank[:7]) > 0 and sum(rank[:6]) < 0 and round(total/norm, 2) == 35.94
          and round(total/relaxed, 2) == 80.92, "Circular cloud bound changed")
    print("008  Cloud   36 frames, 35.94 cm conditional budget, 80.92 cm under the wider displacement")


if __name__ == "__main__":
    inputs()
    for topic, test in (("331p", gibbs), ("wc510", wc510), ("impostors", gaia), ("6993-spin", spin),
                        ("6993-arm", arm), ("6993-return", recurrence),
                        ("6993-path", outer_tail), ("6993-coma", circular_cloud)):
        test(ROOT / "preprints" / topic / "data")
