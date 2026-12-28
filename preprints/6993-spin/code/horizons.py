"""Reacquire the heliocentric histories. A newer fit can alter old predictions."""
import io
import numpy as np
import requests

def fetch(target, step, path):
    options = dict(COMMAND=target, CENTER="500@10", EPHEM_TYPE="VECTORS",
                   START_TIME="1989-12-01", STOP_TIME="2026-01-08", STEP_SIZE=f"{step} d",
                   VEC_TABLE="2", OUT_UNITS="AU-D", REF_PLANE="FRAME", REF_SYSTEM="ICRF",
                   VEC_CORR="NONE", CSV_FORMAT="YES", OBJ_DATA="NO")
    params = {k: f"'{v}'" for k,v in options.items()}
    response = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api",
                            params={**params, "format":"text"}, timeout=120)
    response.raise_for_status()
    head, sep, body = response.text.partition("$$SOE")
    if not sep:
        raise ValueError(head[:500])
    print(head[:350])
    block = body.split("$$EOE")[0]
    values = np.loadtxt(io.StringIO(block), delimiter=",", usecols=(0,2,3,4,5,6,7))
    np.savetxt(path, values, delimiter=",", header="JDTDB,x,y,z,vx,vy,vz", comments="")

if __name__ == "__main__":
    fetch("6993;", 3, "long-6993.csv.gz")
    fetch("399", 2, "long-earth.csv.gz")
