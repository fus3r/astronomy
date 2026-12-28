from pathlib import Path
import numpy as np, pandas as pd, io, sys
from zipfile import ZipFile
from astropy.io import fits

D = Path("epoch")
RA = 91.3893657873
DEC = 3.8339652756
TARGET = 3318035546681086336


def neighbors():
    t = pd.read_csv(D / "field.csv")
    a = t[t.source_id == TARGET].iloc[0]
    u = t[
        (t.source_id != TARGET)
        & (abs(t.phot_g_mean_mag - a.phot_g_mean_mag) < 0.45)
        & (abs(t.bp_rp - a.bp_rp) <= 0.20)
        & (t.ruwe < 1.2)
        & (t.blended == 0)
    ].copy()
    u["sep_deg"] = np.hypot((u.ra - a.ra) * np.cos(np.deg2rad(DEC)), u.dec - a.dec)
    u = u.sort_values("sep_deg").reset_index(drop=True)
    u["group"] = np.where(u.index < 6, 0, (u.index - 6) // 24 + 1)
    u.to_csv(D / "matched.csv", index=False)
    return u
