"""Repeat the 331P analysis from the saved signal maps. Works offline.

usage: python3 replay.py [links diagnostics tests search mass forecast] [--trials N] [--out DIR]
With no stage named, all run. Each stage recomputes its tables in a new directory and compares them with data/."""
import argparse, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
STAGES = ["links", "diagnostics", "tests", "search", "mass", "forecast"]
# The strips cut from the Hubble files are not included. This stands in for the one table read from them.
SHIM = """
import pandas as pd, gibstrip, gibseek
def load(v):
    d = pd.read_csv(gibseek.root / 'per-frame.csv')
    return d[(d.visit == v) & (d.model == 'direct') & (d.which == 'full')].reset_index(drop=True)
gibseek.load = load
{code}
"""


def launch(work, script, *args):
    env = dict(os.environ, PYTHONPATH=str(HERE / "code"), PYTHONDONTWRITEBYTECODE="1", PYTHONWARNINGS="ignore")
    env.update({k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")})
    r = subprocess.run([sys.executable, "-W", "ignore", str(script), *args], cwd=work, env=env, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"{script}\n{r.stdout[-1500:]}\n{r.stderr[-3000:]}")
    return r.stdout


def module(work, name, *args):
    """Run a script of code/ as it was run in the analysis."""
    return launch(work, HERE / "code" / f"{name}.py", *args)


def run(work, code):
    """Run a few lines that call a frozen test. Its hash check needs the original folder and is skipped here."""
    script = work / "step.py"
    script.write_text(SHIM.format(code=code))
    return launch(work, script)


def close(name, a, b, tol):
    gap = float(np.nanmax(np.abs(np.asarray(a, float) - np.asarray(b, float))))
    print(f"  {name}: largest difference {gap:.4f} (allowed {tol})")
    if not gap <= tol:
        sys.exit(f"{name} differs")


def table(where, name):
    return pd.read_csv(where / name)


def links(work, new, a):
    module(work, "gibletters")
    x, y = table(new, "letters.csv"), table(DATA, "letters.csv")
    if len(x) != len(y):
        sys.exit("number of triples differs")
    top = lambda d: d.sort_values("red").head(6)
    if set(zip(top(x).l15, top(x).l17, top(x).l18)) != set(zip(top(y).l15, top(y).l17, top(y).l18)):
        sys.exit("best six chains differ")
    close("chi-square of the six chains", np.sort(top(x).chi2), np.sort(top(y).chi2), 0.05)
    print("  six chains:", ", ".join(f"{r.l15}-{r.l17}-{r.l18} {r.chi2:.1f}/{r.dof}" for r in top(x).itertuples()), "| next", round(x.sort_values("red").red.iloc[6], 1), "per degree of freedom")


def diagnostics(work, new, a):
    for filename in ("omit-season.csv", "shifted-links.txt"):
        (new / filename).unlink(missing_ok=True)
    out = module(work, "linkcheck", "--shifts")
    x, y = table(new, "omit-season.csv"), table(DATA, "omit-season.csv")
    if not x[["chain", "season", "rank"]].equals(y[["chain", "season", "rank"]]):
        sys.exit("season ranks differ")
    close("angular RMS when omitting one season", x.rms_arcsec, y.rms_arcsec, .0001)
    if not np.array_equal(np.loadtxt(new / "shifted-links.txt"), np.loadtxt(DATA / "shifted-links.txt")):
        sys.exit("shifted chain counts differ")
    print("  ", out.strip().splitlines()[-1])


def tests(work, new, a):
    for name, visits in (("december", "icxa02"), ("june", "idnt06"), ("july", "idnt54 idnt55")):
        run(work, f"import gibtest; gibtest.frozen = lambda: None; gibtest.main({name!r}, {visits.split()!r})")
        x, y = table(new, f"test-{name}.csv"), table(DATA, f"test-{name}.csv")
        close(f"{name}, signals", x.sn, y.sn, 0.05)
        if (x.passed != y.passed).any():
            sys.exit(f"{name}: an outcome differs")
        print("  ", " ".join(f"{r.fragment} {r.sn:.1f} {'met' if r.passed else 'missed'}" for r in x.itertuples()))
    run(work, "import gibtest6; gibtest6.frozen = lambda: None; gibtest6.main('july', ['idnt54', 'idnt55'])")
    close("sixth body in July", table(new, "test6-july.csv").sn, table(DATA, "test6-july.csv").sn, 0.05)
    out = run(work, "import gibgroup; gibgroup.frozen = lambda: None; gibgroup.main('july', ['idnt54', 'idnt55'])")
    close("faint members in July", table(new, "group-july.csv").z, table(DATA, "group-july.csv").z, 0.05)
    print("  ", out.split("\n")[0])


def search(work, new, a):
    out = module(work, "gibfinal", "search", str(a.trials))
    x, y = table(new, "final-search.csv"), table(DATA, "final-search.csv")
    x, y = x[x.Z > 5.9], y[y.Z > 5.9]
    if len(x) != len(y):
        sys.exit("number of sources differs")
    close("stack scores of the sources", x.Z, y.Z, 0.05)
    if a.trials == 60:
        def peak_counts(path):
            return [sum(z > 6 for z in row) for row in json.loads((path / "final-null.json").read_text())]
        if peak_counts(new) != peak_counts(DATA):
            sys.exit("shifted peak counts differ")
    print("  ", out.strip().split("\n")[-1])


def mass(work, new, a):
    module(work, "gibsolve")
    module(work, "gibread")
    x, y = json.load(open(new / "final.json")), json.load(open(DATA / "final.json"))
    k = "all seven"
    close("mass (1e11 kg) and its range", [x[k][i] for i in ("mass", "mlo", "mhi")], [y[k][i] for i in ("mass", "mlo", "mhi")], 0.15)
    close("launch day", x[k]["t"], y[k]["t"], 0.15)
    p = "plane A F2 F5 F6"
    close("launch plane, degrees", [x[p]["lat"], x[p]["tilt"]], [y[p]["lat"], y[p]["tilt"]], 0.1)
    print(f"  mass {x[k]['mass']:.1f}e11 kg ({x[k]['mlo']:.1f} to {x[k]['mhi']:.1f} before scaling the errors), {x[k]['date']}, plane tilted {x[p]['tilt']:.1f} degrees")


def forecast(work, new, a):
    for m in ("gibextra", "giblag", "gibforecast"):
        module(work, m)
    close("places in 2027, arcsec", table(new, "forecast.csv")[["east", "north"]], table(DATA, "forecast.csv")[["east", "north"]], 0.05)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stages", nargs="*", choices=STAGES + [[]])
    p.add_argument("--trials", type=int, default=12, help="moved image sets in the search (60 in the paper)")
    p.add_argument("--out", help="keep the recomputed files here")
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as t:
        work = Path(a.out or t)
        new = work / "gibbs"
        new.mkdir(parents=True, exist_ok=True)
        for f in DATA.glob("*.*"):
            shutil.copy(f, new)
        for f in (DATA / "maps").glob("*.npz"):  # stored in half precision
            with np.load(f) as m:
                np.savez(new / f.name, **{k: m[k].astype("f4") if k == "z" else m[k] for k in m.files})
        for s in a.stages or STAGES:
            print(s, flush=True)
            globals()[s](work, new, a)
    print("Replay passed")
