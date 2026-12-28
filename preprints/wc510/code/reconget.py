"""Light curves and fitted distributions published by Leiva et al. (2020)."""

from pathlib import Path
import numpy as np, pandas as pd, hashlib, time, tarfile, sys

root = Path("recon")
root.mkdir(exist_ok=True)
URL = "https://content.cld.iop.org/journals/2632-3338/1/2/48/revision1/"
PAGE = "https://iopscience.iop.org/article/10.3847/PSJ/abb23d"
