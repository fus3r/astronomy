"""Acquire small IBE cutouts for W1 and W2, including frames with a catalog miss."""

import requests, time, io, pandas as pd
from pathlib import Path

root = Path("wi")
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import warnings, sys

warnings.filterwarnings("ignore", category=FITSFixedWarning)
session = requests.Session()


def path(t, b):
    return root / f"{t.tag}-w{b}.fits"


def get(t, b):
    f = path(t, b)
    if f.exists():
        return True
    url = (
        "https://irsa.ipac.caltech.edu/ibe/data/wise/merge/merge_p1bm_frm/"
        + f"{t.scan_id[-2:]}/{t.scan_id}/{int(t.frame_num):03d}/{t.tag}-w{b}-int-1b.fits"
    )
    r = session.get(
        url, params={"center": f"{t.ra_u},{t.dec_u}", "size": "61pix"}, timeout=180
    )
    import gzip

    buf = gzip.decompress(r.content) if r.content[:2] == b"\x1f\x8b" else r.content
    if not r.ok or not buf.startswith(b"SIMPLE"):
        print(t.tag, b, r.status_code, len(buf), buf[:86])
        return False
    a, h = fits.getdata(io.BytesIO(buf), header=True)
    x, y = WCS(h).all_world2pix([[t.ra_u, t.dec_u]], 0)[0]
    assert a.ndim == 2 and max(a.shape) < 95 and abs(h["MJD_OBS"] - t.mjd) < 5e-5
    print(t.tag, b, h["MAGZP"], a.shape, round(x, 2), round(y, 2))
    f.write_bytes(buf)
    time.sleep(0.65)
    return True


def run(nums, band=(2, 1)):
    for v in nums:
        f = root / f"epoch{v}.csv"
        if not f.exists():
            continue
        t = pd.read_csv(f, dtype={"scan_id": str, "tag": str})
        for b in band:
            for row in t.itertuples():
                try:
                    get(row, b)
                except requests.RequestException as e:
                    print(v, row.tag, str(e)[:102])


if __name__ == "__main__":
    run([int(j) for j in sys.argv[1:]] or range(18))
