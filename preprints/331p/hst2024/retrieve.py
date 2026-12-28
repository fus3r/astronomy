"""Download the public GO-17540 reference products to an explicit local directory."""
import argparse
from hashlib import sha256
from pathlib import Path
import time

import pandas as pd
import requests

from forecast import HERE, product


def retrieve(directory):
    directory.mkdir(exist_ok=True, parents=True)
    table = pd.read_csv(HERE / "exposures.csv")
    for row in table.itertuples():
        name = row.obs_id + "_flc.fits"
        path = directory / name
        if not path.exists():
            reply = requests.get("https://mast.stsci.edu/api/v0.1/Download/file",
                                 params={"uri": "mast:HST/product/" + name}, timeout=120)
            reply.raise_for_status()
            if sha256(reply.content).hexdigest() != row.sha256:
                raise ValueError(f"{name} changed. Check MAST calibration history before comparing.")
            with path.open("xb") as file:
                file.write(reply.content)
            time.sleep(.8)
        product(directory, row)
        print(f"{row.Index + 1}/{len(table)} verified {name}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    retrieve(parser.parse_args().directory)
