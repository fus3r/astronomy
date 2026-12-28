"""Emit the final integer pattern, including all geometric loss terms."""
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from paired import reference, N, interpolate

def pattern():
    _,a,_=reference(ROOT/'refined',slabs=24)
    for i in range(-14,10):
        for r,v in ((i,1),(45-i,-1),(-45-i,-1)):
            knots=v*a[N+r,N+40:N+377:8]
            if np.any(knots%8) or not np.array_equal(v*a[N+r],interpolate(knots//8)):
                raise ArithmeticError("horizontal interpolation")
            print(*(knots//8))

if __name__=="__main__":
    pattern()
