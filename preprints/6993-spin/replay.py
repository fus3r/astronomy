"""Repeat the spin analysis in a fresh directory, with optional image-level checks."""
import argparse
import csv
import gzip
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
DATA = ROOT/"data"
CODE = ROOT/"code"

def compare(out,name,archive=None):
    original = DATA/(archive or name)
    a = pd.read_csv(original,keep_default_na=False)
    b = pd.read_csv(out/name,keep_default_na=False)
    pd.testing.assert_frame_equal(a,b,check_exact=False,atol=2e-7,rtol=2e-7)
    print("Matched",name,flush=True)

def validate_plan():
    for path in (DATA/"plans").glob("*.sha256"):
        for record in path.read_text().splitlines():
            digest,name = record.split()
            item = Path(name).name
            source = (CODE if item.endswith(".py") else DATA if item.endswith(".csv") else path.parent)/item
            if sha256(source.read_bytes()).hexdigest()!=digest:
                raise ValueError(f"Different from the dated file: {item}")

def raw_wise(out,cache):
    with zipfile.ZipFile(DATA/"fields.zip") as z:
        z.extractall(out)
    with requests.Session() as session, open(DATA/"wiinputs.csv") as f:
        for record in csv.DictReader(f):
            name = record["path"]
            if cache:
                data = (cache/name).read_bytes()
            else:
                r = session.get(record["url"],timeout=120)
                r.raise_for_status()
                data = r.content
                if data.startswith(b"\x1f\x8b"):
                    data = gzip.decompress(data)
            if sha256(data).hexdigest()!=record["sha256"]:
                raise ValueError(f"Archive product changed: {name}")
            (out/name).write_bytes(data)

def run(base,images=False,cache=None):
    out = base/"spin"
    out.mkdir()
    def execute(program,*args):
        env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",
                   VECLIB_MAXIMUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
        subprocess.run([sys.executable,str(CODE/(program+".py")),*args],
                       cwd=out,env=env,check=True)
    validate_plan()
    shutil.copy(DATA/"fink.csv",base/"6993-sso.csv")
    for name in ("gaiaobs.csv","target-vectors.csv.gz","earth-vectors.csv.gz",
                 "tessvec21.txt","tessvec25.txt","heatcontrol.csv"):
        shutil.copy(DATA/name,out)
    execute("rotation")
    compare(out,"photometry.csv")
    execute("ellspin")
    # Equivalent local minima can exchange order or longitude on another platform.
    alt = pd.read_csv(out/"ellpre.csv")
    ref = pd.read_csv(DATA/"ellpre.csv")
    for sign in (-1,1):
        for frame in (alt,ref):
            if (sign*frame.B>0).sum()==0:
                raise ValueError("Missing optical pole")
        for key,tol in (("cost",.01),("P",.000001)):
            if abs(alt[sign*alt.B>0].iloc[0][key]-ref[sign*ref.B>0].iloc[0][key])>tol:
                raise ValueError(f"Different optical optimum for {key}")
    shutil.copy(DATA/"ellpre.csv",out)
    if images:
        if cache:
            for row in (DATA/"raw-tess.sha256").read_text().splitlines():
                digest,name = row.split()
                if sha256((cache/name).read_bytes()).hexdigest()!=digest:
                    raise ValueError(f"Cached TESS file differs: {name}")
                shutil.copyfile(cache/name,out/name)
        else:
            execute("tessget","43","44","45","92")
        execute("tessblind")
        compare(out,"tessblind.csv","firstall.csv")
        execute("tessadd")
        compare(out,"tessinjections.csv")
        raw_wise(out,cache)
        execute("wiforce")
        compare(out,"wiforced.csv")
    else:
        shutil.copy(DATA/"wiforced.csv",out)
    execute("wiphase")
    for name in ["wiphase.csv","wispinvis.csv"]:
        compare(out,name)
    for program,outputs in [("predict",["predictions"]),("score",["era","dates","omit"]),
                            ("curvature",["sensitivity"]), ("aliases",["aliases","profiles"]),("cap",["cap"]),
                            ("transfer",["transfer"]),("forecast",["forecast"])]:
        execute(program)
        for file in outputs:
            compare(out,file+".csv")
    print("Spin analysis reproduced",flush=True)

if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--images",action="store_true",help="Re-extract from TESS and WISE products")
    p.add_argument("--cache",type=Path,help="Local archive cache with the original TESS ZIP files and wi/ directory")
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        run(Path(folder),args.images,args.cache)
