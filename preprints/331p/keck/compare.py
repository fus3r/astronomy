"""Reproduce the 2014 comparison, conditional on the orientation of the published profile."""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
EPOCH = "2014-08-26T10:00:00"
# Drahus et al. (2015), section 4 and Fig. 4. These are separations, in arcsec.
PEAKS = (3.1, 12.6, 22.1, 29.3)
TOLERANCE = 0.45
TEST = ("F2", "F3", "F5")
BLEND = ("F1", "F4", "F6")
FAINT = tuple(f"n{i}" for i in range(1, 11))


def predictions():
    with (HERE / "predictions.csv").open() as f:
        rows = {r["track"]: r for r in csv.DictReader(f) if r["utc"] == EPOCH}
    assert {k for k in TEST + BLEND if float(rows[k]["gap"]) >= 1.2} == set(TEST)
    return {k: float(r["along"]) for k, r in rows.items()}


def compare(positions, sign):
    peaks = [sign * s for s in PEAKS]
    claimed = set()
    rows = []
    for group, names in [("control", ("B/C", "A")), ("primary", TEST),
                          ("blend", BLEND), ("exploratory", FAINT)]:
        if sign < 0 and group != "control":
            break  # Only the two controls can be used to check the reverse interpretation.
        for name in names:
            lo, hi = ((3.37, 3.62) if name == "B/C" else (positions[name], positions[name]))
            # Fig. 4 covers at least -20 to +30 arcsec in the authors' convention.
            assert -20 <= min(sign * lo, sign * hi) and max(sign * lo, sign * hi) <= 30
            def gap(s):
                return max(lo - s, s - hi, 0)
            peak = min(peaks, key=gap)
            matches = [p for p in peaks if p not in claimed and gap(p) <= TOLERANCE]
            if group in ("primary", "control"):
                assert len(matches) <= 1
                claimed.update(matches)
                status = "match" if matches else "miss"
            else:
                status = "unscored"
            rows.append(dict(group=group, track=name, lo=f"{lo:.5f}", hi=f"{hi:.5f}",
                             closest=f"{peak:.1f}", difference=f"{gap(peak):.5f}", status=status))
    return rows


if __name__ == "__main__":
    pos = predictions()
    result = compare(pos, 1)
    assert [r["track"] for r in result if r["status"] == "match"] == ["B/C", "A", "F3"]
    # Reversing the sign invalidates the controls. Avoid treating that as a fit for orientation.
    assert all(r["status"] == "miss" for r in compare(pos, -1))
    with (HERE / "comparison.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)
    print("Conditional on the positive side pointing WSW, both controls match and 1/3 targets match.")
    print("The published profile does not independently establish a celestial orientation.")
