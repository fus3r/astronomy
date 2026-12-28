"""Reproduce the previous-revolution test in a new directory."""
from pathlib import Path
import os, sys, shutil, subprocess, argparse, zipfile, hashlib, time
import pandas as pd
import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
CODE = ROOT / "code"
SPIN = ROOT.parent / "6993-spin"

def init(out):
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Choose an empty output directory")
    for f in ["target-vectors.csv.gz","earth-vectors.csv.gz","ellpre.csv"]:
        shutil.copy(SPIN/"data"/f,out)
    env = {**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
           "VECLIB_MAXIMUM_THREADS":"1","PYTHONDONTWRITEBYTECODE":"1",
           "PYTHONPATH":os.pathsep.join(map(str,[CODE,SPIN/"code"]))}
    def run(file,*args):
        print("Running",file,*args,flush=True)
        subprocess.run([sys.executable,"-u",str(CODE/file),*args],cwd=out,env=env,check=True)
    return run

def verify(out,patterns):
    for pattern in patterns:
        paths = sorted(DATA.glob(pattern))
        if not paths:
            raise FileNotFoundError(pattern)
        for orig in paths:
            got = out/orig.relative_to(DATA)
            if got.read_bytes()==orig.read_bytes():
                continue
            if orig.suffix==".npz":
                with np.load(orig) as a, np.load(got) as b:
                    for name in a.files:
                        if name=="tag":
                            np.testing.assert_array_equal(a[name],b[name])
                        else:
                            np.testing.assert_allclose(a[name],b[name],rtol=2e-6,atol=2e-8)
            else:
                pd.testing.assert_frame_equal(pd.read_csv(orig),pd.read_csv(got),
                    check_dtype=False,check_exact=False,atol=2e-6,rtol=2e-6)
            print("Numerically matched",orig.name,flush=True)

def obtain(out,stem,cache):
    d = pd.read_csv(DATA/(stem+"inputs.csv"))
    with requests.Session() as s:
        for i,t in enumerate(d.itertuples()):
            path = out/t.path
            path.parent.mkdir(exist_ok=True,parents=True)
            if cache:
                original = (cache/t.path).resolve()
                if not original.is_file():
                    raise FileNotFoundError(original)
                path.symlink_to(original)
            else:
                r = s.get(t.url,timeout=140)
                r.raise_for_status()
                path.write_bytes(r.content)
                time.sleep(1.5)
            if hashlib.sha256(path.read_bytes()).hexdigest()!=t.sha256:
                raise ValueError(f"{path} differs from the original cutout")
            if (i+1)%25==0:
                print("Verified",i+1,"of",len(d),flush=True)

def main(out,mode,cache):
    run = init(out)
    full = mode=="full"
    for tab in ("old","summer"):
        with zipfile.ZipFile(DATA/(tab+"fields.zip")) as z:
            z.extractall(out)
        if full:
            obtain(out,tab,cache)
    if full:
        run("ztfphot.py","previous","early","reserved")
        verify(out,["ztf/work*.csv"])
    else:
        for name in ("flipactiveraw.csv.gz","flippreviousraw.csv.gz","frames.csv",
                     "injections.csv.gz","response.csv.gz","nodes.npz","sky.npz","daily.npz"):
            shutil.copy(DATA/name,out)
    run("returning.py")
    run("fliptest.py","forecast",*(["active","previous"] if full else []))
    if full:
        run("camera.py")
        run("nodes.py")
        run("sky.py")
        run("daily.py")
    else:
        run("summaries.py")
    verify(out,["returndirections.csv","flip*.csv*","frames.csv","injections.csv.gz",
                "response.csv.gz","nodes.npz","sky.npz","daily.npz"])
    print("Verified image measurements",mode,flush=True)
    for name in ("weights.csv","skipweights.csv.gz","daily-weights.csv","daily-skip.csv.gz"):
        shutil.copy(DATA/name,out)
    run("compare.py")
    run("witness.py")
    run("brightness.py")
    verify(out,["models.csv","recovery.csv","mixture.csv","leave.csv","offaxis.csv",
                "witness.csv","drop.csv","daily-smooth.csv","daily-drop.csv","daily-scores.csv"])
    print("PASS",mode,flush=True)

if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["summaries","full"])
    p.add_argument("out",type=Path)
    p.add_argument("--cached",type=Path)
    args = p.parse_args()
    main(args.out.resolve(),args.mode,args.cached)
