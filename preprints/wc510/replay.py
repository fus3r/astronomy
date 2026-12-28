"""Replay the numerical reductions in a new directory, without archive queries."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
CODE = HERE / "code"
env = {
    **os.environ,
    "PYTHONDONTWRITEBYTECODE": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MPLBACKEND": "Agg",
}
env.pop("PYTHONPATH", None)


def call(*args):
    print("Running", *args, flush=True)
    subprocess.run(args, env=env, check=True)


def run(file, *args):
    call(sys.executable, "-u", CODE / (file + ".py"), *map(str, args))


def compare(path, columns=None, tol=2.0e-6):
    p = pd.read_csv(path)
    q = pd.read_csv(DATA / path)
    if columns:
        p = p[columns]
        q = q[columns]
    pd.testing.assert_frame_equal(p, q, atol=tol, rtol=tol, check_exact=False)
    print("Matched", path, len(q), flush=True)


def gaia(stress):
    source = DATA / "epoch"
    work = Path("epoch")
    work.mkdir()
    for pattern in [
        "stars*.zip",
        "object-astrometry.zip",
        "gaia.csv",
        "field.csv",
        "object-scores.csv",
        "weights.csv",
    ]:
        for f in source.glob(pattern):
            shutil.copyfile(f, work / f.name)
    call(
        sys.executable,
        "-c",
        f"import sys; sys.path.insert(0,{str(CODE)!r}); from epochget import neighbors; assert len(neighbors())==218",
    )
    compare("epoch/matched.csv", tol=1.0e-10)
    run("epochassess", "field", "survey")
    compare("epoch/field-fit.csv", tol=1.0e-7)
    compare("epoch/planted-field.csv", tol=1.0e-7)
    if stress:
        run("epochplant", "small", 6, 12)
        compare("epoch/planted-12.csv", tol=1.0e-6)
    shutil.copyfile(source / "target.zip", work / "target.zip")
    run("epochassess", "field", "reveal")
    for f in source.glob("target13-*.csv"):
        compare("epoch/" + f.name, tol=1.0e-7)
    if stress:
        run("epochgain", "all")
        compare("epoch/gain.csv", tol=1.0e-6)
    run("epochgeom")
    compare("epoch/motion.csv", tol=1.0e-10)
    # The optimizer is outside the proof. Reuse its signed weights, check
    # their Gram matrices exactly, and regenerate the concrete Lean tables.
    # Preserve the recorded decimal rounding across floating-point libraries.
    f = work / "motion.csv"
    q = pd.read_csv(f)
    t = pd.read_csv(source / "motion.csv")
    np.testing.assert_array_equal(q.tid, t.tid)
    for k in ["res", "nx", "ny", "dt", "dp"]:
        np.testing.assert_allclose(q[k], t[k], rtol=0.0, atol=1.0e-8)
    f.rename(work / "motion-recomputed.csv")
    shutil.copyfile(source / "motion.csv", f)
    run("epochverify", "--write")
    assert (work / "motion.json").read_bytes() == (source / "motion.json").read_bytes()
    compare("epoch/bounds.csv", tol=1.0e-10)
    run("epochverify")
    (work / "lean").mkdir()
    run("epochlean", work / "lean")
    for name in ["ScanLong.lean", "ScanCross.lean"]:
        assert (work / "lean" / name).read_bytes() == (
            HERE.parents[1] / "lean" / name
        ).read_bytes()
    print("Gaia measurements and the two Lean inputs match", flush=True)


def shapes():
    """Perturb the assumed force law while retaining the same angular data."""
    call(
        os.environ.get("CXX", "c++"),
        "-O3",
        "-std=c++17",
        "-shared",
        "-fPIC",
        CODE / "wcshape.cpp",
        "-o",
        "recon/polar.so",
    )
    run("wcshape", "check", "paths")
    compare(
        "recon/shape-test.csv",
        ["a", "e", "Q", "P", "mass", "radial", "advance"],
        0.000002,
    )
    compare(
        "recon/curve-shape.csv",
        ["code", "swap", "Q", "mass", "azimuth", "e", "loss"],
        0.001,
    )
    run("wcsearch", "T3", "T5", "M5", "M6", "P3", "T6")
    d = pd.concat([pd.read_csv(x) for x in sorted(Path("recon").glob("??-shape.csv"))])
    d["family"] = pd.cut(
        d.azimuth,
        [0.0, 6.247, 6.547, 12.73, 12.85, 1000.0],
        labels=["very short", "short", "middle", "long", "longer"],
    )
    d["steady"] = d["swap"] % 8 == 0
    d["k"] = 1
    group = ["code", "Q", "family", "steady"]
    g = (
        d.groupby(group, observed=True)
        .k.sum()
        .reset_index()
        .rename(columns={"k": "retained"})
    )
    q = (
        d.sort_values("loss")
        .drop_duplicates(group)
        .merge(g, on=group)
        .drop(columns="k")
    )
    path = Path("recon/shape-branches.csv")
    q.to_csv(path, index=False)

    # Counts of marginal stationary points can vary across numerical libraries.
    def key(path):
        c = pd.read_csv(path)
        v = (
            c[c.family.isin(["short", "long"])]
            .sort_values("loss")
            .drop_duplicates(["family", "Q"])
        )
        return v.sort_values(["family", "Q"])[
            ["family", "Q", "loss", "azimuth", "mass"]
        ].reset_index(drop=True)

    pd.testing.assert_frame_equal(key(path), key(DATA / path), atol=0.002, rtol=0.002)
    print("Matched the best short and long solutions at each quadrupole", flush=True)


def stages(mode, stress=False):
    if mode == "shape":
        Path("recon").mkdir()
        for pattern in [
            "final6-??-groups.csv",
            "final5-??-inputs.txt",
            "reserved-time.csv",
        ]:
            for f in (DATA / "recon").glob(pattern):
                shutil.copyfile(f, Path("recon") / f.name)
        call(
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-fPIC",
            "-shared",
            CODE / "reconlik.cpp",
            "-o",
            "recon/lik.so",
        )
        return shapes()
    if mode in ["gaia", "all"]:
        gaia(stress)
    if mode == "gaia":
        return
    imports = {
        "binary": "selection.csv ephem.csv ephemwc-*.txt ephemtest-0.txt prop.csv reveal-files.csv ini4-main-seeds.txt",
        "recon": "figures.csv sites.csv psjabb23df3.tar.gz ephem-geo.txt ephem-mohave.txt",
    }
    if mode not in ["images", "all"]:
        imports["binary"] += (
            " *4-main-visits.csv *4-main-inputs.txt full4-time.csv reveal-full4.csv"
        )
    if mode in ["images", "joint"]:
        imports["binary"] += (
            " final5-visits.csv final5-inputs.txt final5-combined-groups.csv"
        )
    if mode == "images":
        imports["recon"] += " final6-best.csv"
    for sub, patterns in imports.items():
        Path(sub).mkdir()
        for pattern in patterns.split():
            for f in (DATA / sub).glob(pattern):
                shutil.copyfile(f, Path(sub) / f.name)
    if mode in ["images", "all"]:
        run("twinreplay", "ini4")
        run("twinreplay", "simulate")
        compare("binary/full4-time.csv")
        if mode == "images":
            run("wcfigure", "offline")
    if mode == "images":
        return

    def compile(source, target, *flags):
        call(
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++17",
            "-I",
            CODE,
            *flags,
            CODE / (source + ".cpp"),
            "-o",
            target,
        )

    if mode in ["orbits", "all"]:
        Path("binary/checked").mkdir()
        for source, target in [
            ("twokepler", "solve"),
            ("twinadd", "add"),
            ("twindraw", "draw"),
        ]:
            compile(source, "binary/checked/" + target)
        for label in ["ini4", "full4"]:
            name = label + "-main"
            file = label + "-clean"
            call(
                "binary/checked/solve",
                f"binary/{name}-inputs.txt",
                f"binary/{file}.csv",
                "0",
                "270",
                "57",
                "8",
                "50",
                "0",
            )
            run("twincross", name, file)
            if label == "ini4":
                call(
                    "binary/checked/draw",
                    f"binary/{name}-inputs.txt",
                    f"binary/{name}-seeds.txt",
                    f"binary/{name}-draw.csv",
                    "4096",
                )
                run("twinpredict", "report", name)
                compare("binary/ini4-main-sensitivity.csv", tol=3.0e-5)
        run("twinfive", "full4", "final5", "full4-clean")
        compare("binary/final5-visits.csv")
        call(
            "binary/checked/solve",
            "binary/final5-inputs.txt",
            "binary/final5-independent.csv",
            "0",
            "240",
            "25",
            "16",
            "70",
            "0",
        )
        run("twinmerge", "final5")
        compare(
            "binary/final5-combined-groups.csv",
            ["swap", "circ", "loss", "period", "mass"],
            tol=2.0e-5,
        )
    if mode == "orbits":
        return
    compile("reconlik", "recon/lik.so", "-shared", "-fPIC")
    run("twineph")
    compare("binary/ephem.csv", tol=1.0e-11)
    run("reconplane")
    run("reconjpl")
    compare("recon/projected.csv.gz", tol=1.0e-7)
    run("reconfit", "check", "equal", "circle", "ellipse")
    for key in ["equal", "circle", "ellipse"]:
        p = "recon/maximum-" + key + ".csv"

        def best(f):
            return pd.read_csv(f).groupby("model").gain.max().sort_index()

        pd.testing.assert_series_equal(best(p), best(DATA / p), atol=0.015, rtol=0.0)
    run("reconsmc", "circle", 4096, 12, 4)
    run("reconis", "circle")
    compare("recon/evidence-circle.csv", ["model", "mode", "logz"], 0.001)
    if stress:
        for key in ["ellipse", "rms", "flat", "wide", "track"]:
            run("reconsmc", key, 4096, 14 if key == "ellipse" else 12, 3)
            run("reconis", key)
            compare("recon/evidence-" + key + ".csv", ["model", "mode", "logz"], 0.002)
        run("reconclock")
        run("reconloo")
        compare("recon/omissions.csv", ["omitted", "model", "logz"], 0.003)
    if mode == "occultation":
        return
    compile("reconadd", "recon/six")
    run("reconjoin", "final5", "final6")
    run("reconforward")
    if mode == "all":
        run("wcfigure", "offline")
    for tag in ["M5", "T5", "M6", "T6", "P3", "T3"]:
        p = "recon/final6-" + tag + "-groups.csv"

        def rows(path):
            q = pd.read_csv(path)
            return q[(q.circ == 0) & (q.loss <= 32.0)][
                ["swap", "loss", "period", "mass"]
            ].reset_index(drop=True)

        pd.testing.assert_frame_equal(rows(p), rows(DATA / p), atol=2.0e-4, rtol=2.0e-4)
    if stress:
        shapes()
    run("reconmodes", "modes", 32768, 32, 4)
    run("reconsum")
    compare("recon/blind.csv", ["model", "visit", "pa", "sep"], 0.0002)
    compare(
        "recon/modes-sensitivity.csv",
        ["prior", "scatter", "near13", "near6", "short_star"],
        0.004,
    )
    compare(
        "recon/modes-parameters.csv",
        ["model", "prior", "period", "mass", "ecc", "sepStar", "paStar"],
        0.003,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage",
        choices=["images", "orbits", "occultation", "joint", "gaia", "shape", "all"],
    )
    parser.add_argument(
        "--stress",
        action="store_true",
        help="Repeat sensitivity analyses including the 12 station omissions.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="Save results in a new directory. The default uses temporary storage.",
    )
    a = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        here = Path.cwd()
        folder = Path(work)
        if a.out:
            folder = a.out.resolve()
            folder.mkdir(parents=True, exist_ok=False)
        try:
            os.chdir(folder)
            stages(a.stage, a.stress)
            print("Replay passed", a.stage, flush=True)
        finally:
            os.chdir(here)


if __name__ == "__main__":
    main()
