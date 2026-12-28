from pathlib import Path
import requests, time, zipfile, sys


def get(n, m=17):
    fn = Path(f"tess{n:02}_{m}.zip")
    if fn.exists():
        return True
    temp = fn.with_suffix(".tmp")
    with requests.get(
        "https://mast.stsci.edu/tesscut/api/v0.1/moving_target/astrocut",
        params=dict(obj_id="6993", y=m, x=m, sector=n),
        timeout=360,
        stream=True,
    ) as r:
        print(
            n,
            m,
            r.status_code,
            r.headers.get("Content-Type"),
            r.headers.get("Content-Length"),
            flush=True,
        )
        if not r.ok or "json" in r.headers.get("Content-Type", ""):
            print(r.text[:230])
            return False
        with temp.open("wb") as fp:
            for b in r.iter_content(131072):
                fp.write(b)
                if fp.tell() % (4 * 1024 * 1024) == 0:
                    print("bytes", fp.tell())
        if not zipfile.is_zipfile(temp):
            print(temp.stat().st_size, temp.read_bytes()[:130])
            return False
        with zipfile.ZipFile(temp) as z:
            print([(k.filename, k.file_size) for k in z.infolist()][:7])
            assert z.testzip() is None
        temp.rename(fn)
        return True


if __name__ == "__main__":
    for n in [int(k) for k in sys.argv[1:]]:
        try:
            get(n)
        except requests.RequestException as e:
            print(e)
        time.sleep(2)
