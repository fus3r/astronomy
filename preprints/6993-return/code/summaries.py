"""Recompute the original estimates and controls from projected pixel products."""
import pandas as pd
from fliptest import result

if __name__=="__main__":
    for part in ["active","previous"]:
        stem = "flip"+part
        result(pd.read_csv(stem+"raw.csv.gz"),stem)
