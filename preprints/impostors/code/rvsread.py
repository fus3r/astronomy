"""Gaia DR4 epoch RVS spectra: read, normalise and measure line displacement and extra width per transit."""
import io,glob,re,numpy as np,pandas as pd
from zipfile import ZipFile
from astropy.io import fits
from pathlib import Path
R=Path('impostors/rvs/epoch');C=299792.458
def times(tid):
    rev=((np.asarray(tid,dtype='int64')>>17)&0x000003FFFFFFFFFF)*.0002048/21600.
    return 2015.+(rev-1717.6256)/1461.-2017.5
def load(paths):
    """source_id -> (transit ids, wavelength, flux, error)"""
    out={}
    for p in paths:
        with ZipFile(p) as z:
            for n in z.namelist():
                m=re.search(r'_(\d+)-(\d+)\.fits$',n)
                if not m:continue
                with fits.open(io.BytesIO(z.read(n)),memmap=False) as t:
                    d=t[1].data;out.setdefault(int(m[1]),[]).append((int(m[2]),np.array(d['wavelength'],float),np.array(d['flux'],float),np.array(d['flux_error'],float)))
    return {k:(np.array([x[0] for x in sorted(v,key=lambda x:x[0]>>17)]),v[0][1],np.stack([x[2] for x in sorted(v,key=lambda x:x[0]>>17)]),np.stack([x[3] for x in sorted(v,key=lambda x:x[0]>>17)])) for k,v in out.items()}
