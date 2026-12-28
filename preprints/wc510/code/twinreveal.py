"""Evaluate the reserved WC510 visit exactly as recorded in binary-forecast.md."""

from twingroup import *
import twinwide as wide


def diff(a, b):
    return abs((a - b + 90.0) % 180.0 - 90.0)


def split(profile):
    data = dataset("ifm605")
    assert len(data) == 6
    rows = []
    for part, ds in [("whole", data), ("first", data[:3]), ("last", data[3:])]:
        u = Group(ds, profile).sweep(wide=True)
        rows.append(u.assign(part=part))
    d = pd.concat(rows)
    d.to_csv(base / ("reveal-" + profile + ".csv"), index=False)
    print(
        d[(d.hyp == "0.8") | (d.part == "whole")][
            [
                "hyp",
                "part",
                "sep",
                "pa",
                "e",
                "nort",
                "score",
                "cost",
                "ratio",
                "focus",
                "aniso",
                "se",
                "sn",
            ]
        ]
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    f = d[d.hyp == "0.8"].set_index("part")
    all_ = f.loc["whole"]
    pre = pd.read_csv(base / ("ifm605-" + profile + "-groups.csv"))
    pd.testing.assert_frame_equal(
        pre.assign(hyp=pre.hyp.astype(str)),
        rows[0].drop(columns="part"),
        check_exact=False,
        atol=1.0e-7,
        rtol=1.0e-7,
    )
    da = diff(all_.pa, 287.0)
    ds = abs(f.loc["first"].sep - f.loc["last"].sep)
    dp = diff(f.loc["first"].pa, f.loc["last"].pa)
    ans = dict(
        sep=all_.sep,
        pa=all_.pa,
        error=da,
        score=all_.score,
        ds=ds,
        dp=dp,
        position=15 <= all_.sep <= 45 and da <= 20,
        signal=all_.score >= 25,
        replicate=ds <= 15 and dp <= 25,
    )
    print("criteria", ans, flush=True)
    pd.DataFrame([ans]).to_csv(
        base / ("reveal-" + profile + "-status.csv"), index=False
    )


def background(profile):
    from twintime import widevisit
    from twinplant import primary

    q = choose("reveal")
    x, y, _ = locate(ranked(q))
    w = widevisit("ifm605", (x, y))
    out = Group(w, profile).sweep(wide=True)
    print(
        out[["hyp", "e", "nort", "sep", "pa", "score", "cost", "ratio"]]
        .round(3)
        .to_string(index=False)
    )
    out.to_csv(base / ("reveal-" + profile + "-wide.csv"), index=False)


def variants(profile):
    d = dataset("ifm605")
    from twinplant import primary

    rows = []
    for var, opts in [
        ("red", {"color": 1.5}),
        ("blue", {"color": 0.0}),
        ("narrow", {"radius": 4.5}),
        ("outer", {"radius": 7.2}),
        ("noise", {"sysfrac": 0.0}),
        ("loose", {"sysfrac": 0.060}),
    ]:
        g = Group(d, profile, **opts)
        one, r = g.search(0.8, wide=True)
        rows.append(dict(variant=var, **g.table(one, r[0], 0.8)))
    t = pd.DataFrame(rows)
    t.to_csv(base / ("reveal-" + profile + "-variants.csv"), index=False)
    print(
        t[["variant", "e", "nort", "sep", "pa", "score", "cost"]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    for method in sys.argv[2:]:
        globals()[method](sys.argv[1])
