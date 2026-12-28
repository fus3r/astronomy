"""Check exact MPC number against the two published 2026 spin tables."""
from hashlib import sha256
import requests

TABLES = {
    "spin_results": "160c1f8c69d54e94255ac4439634294f9f8d0421c0a34413f1a9827b4254ba02",
    "spin_results_partial": "8239fe3fd241bb8d9747224784926f0892e4806f14852ec013192f14f73db465",
}
if __name__=="__main__":
    for key,digest in TABLES.items():
        r = requests.get(f"https://zenodo.org/api/records/22812438/files/{key}/content",timeout=120)
        r.raise_for_status()
        if sha256(r.content).hexdigest()!=digest:
            raise ValueError(f"{key} changed")
        rows = [s for s in r.text.splitlines()[1:] if s[:7].strip()]
        print(key, len(rows), "rows. Matches", [s for s in rows if int(s[:7])==6993])
