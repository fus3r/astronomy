"""Rebuild the public sample from the two sets of decisions in labels.csv."""
from pathlib import Path
import numpy as np
import pandas as pd

data = Path(__file__).resolve().parent / "data"
d = pd.read_csv(data / "labels.csv", dtype=str, keep_default_na=False)
if not d.source_id.is_unique:
    raise ValueError("two rows have the same Gaia identifier")

# Same split and extended-model rule as code/labels.py.
g1, g2, z = (pd.to_numeric(d[c], errors="coerce") for c in ("g_one", "g_two", "z_extended"))
strong = (g1.isna() | (g1 > .4)) & (g2.isna() | (g2 > .4)) & (z > 3)
image, spectrum = d.verdict.eq("twin"), d.rv_verdict.eq("twin")
clear_i, clear_s = d.verdict.str.startswith("cleared"), d.rv_verdict.eq("cleared")
status = np.select(
    [(image & clear_s) | (clear_i & spectrum), spectrum | (image & strong),
     image, clear_i | clear_s, d.final.eq("unmeasured")],
    ["conflict", "candidate", "provisional", "cleared", "unmeasured"],
    default="undecided",
)
out = d[["source_id", "key", "evidence", "ra", "dec", "period", "gain", "se",
         "rv_doppler", "rv_e_doppler", "fresh"]].copy()
out.insert(2, "status", status)
print(out.status.value_counts().to_string())
out.to_csv(data / "catalog.csv", index=False)
