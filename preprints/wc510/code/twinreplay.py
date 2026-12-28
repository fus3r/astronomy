"""Run in an empty scratch directory. Refit the HST samples and benchmark pairs offline."""

from pathlib import Path
import numpy as np, pandas as pd
import sys, shutil, hashlib, io, json
from zipfile import ZipFile

here = Path(__file__).resolve().parents[1] / "data" / "binary"
out = Path("binary")


def cutout(tag, kind="native"):
    return out / kind / (tag + ".npz")


def read(tag, kind="native"):
    with np.load(cutout(tag, kind)) as data:
        meta = json.loads(str(data["meta"]))
        i = int(data["row"])
        j = int(data["col"])
        h, w = data["z"].shape
        allpix = []
        for key in ["z", "q", "r"]:
            v = data[key]
            a = np.full(
                tuple(data["shape"]), 1 if key == "q" else np.nan, dtype=v.dtype
            )
            a[i : i + h, j : j + w] = v
            allpix.append(a)
    return meta, *allpix


def unpack(kind):
    q = pd.read_csv(here / (kind + "-files.csv"))
    target = out / kind if kind in ("native", "core") else out
    target.mkdir(exist_ok=True, parents=True)
    with ZipFile(here / (kind + ".zip")) as z:
        for t in q.itertuples():
            if kind in ("native", "core"):
                name = t.obs_id + ".npz"
                buf = z.read(kind + "/" + name)
                sha = t.cutout_sha256
            else:
                name = t.obs_id + "-wide.npz"
                buf = z.read("binary/" + name)
                sha = t.sha256
            assert hashlib.sha256(buf).hexdigest() == sha, t.obs_id
            (target / name).write_bytes(buf)


def setup(label):
    import twinfield as tf

    assert here != out.resolve(), "Use a scratch directory"
    out.mkdir(exist_ok=True)
    for k in ["native", "wide", "end"]:
        unpack(k)
    for src in [
        "selection.csv",
        "ephem.csv",
        "literature.csv",
        label + ".csv",
        label + ".npz",
    ]:
        shutil.copyfile(here / src, out / src)
    tf.pull = read
    tf.location = cutout


def replay(label="full4", synthetic=False):
    ref = {"full4": "finalstars", "ini4": "initial"}[label]
    setup(ref)
    import twinepsf, twingroup, twintime, twinreveal, twinlitfit, twinplant

    twinepsf.train(ref, label, 4)
    visits = twintime.STUDY + ["iez905", "iez906"]
    for visit in visits + ["ifm605"]:
        twingroup.analyze(visit, label)
    twintime.run(label, visits)
    for method in (twinreveal.split, twinreveal.variants, twinreveal.background):
        method(label)
    twinlitfit.run(label)
    checks = [
        label + "-main-visits.csv",
        label + "-litcheck.csv",
        "reveal-" + label + ".csv",
        "reveal-" + label + "-status.csv",
        label + "-by-frame.csv",
    ]
    if synthetic:
        key = "fullplant" if label == "full4" else "pl4plus"
        twinplant.controls(ref, key, True, 4)
        checks.append(key + ".csv")
    for file in checks:
        q = pd.read_csv(out / file)
        s = pd.read_csv(here / file)
        pd.testing.assert_frame_equal(q, s, rtol=1.0e-6, atol=2.0e-6)
        print("checked", file, len(q))


if __name__ == "__main__":
    replay("ini4" if "ini4" in sys.argv else "full4", "simulate" in sys.argv)
