"""Recalculate the archived decisions, exact Lean inputs and exploratory mixtures."""
from pathlib import Path
import subprocess
import sys
import measure
from extract import verify_daily
from certificate import generate
from audit import rules, compare

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    verify_daily()
    tests = rules("bj4")
    for key, sample in measure.measurements(True):
        checks = compare(tests[sample["test"]], sample)
        status = ["pass" if r["passed"] else "missing" if r["passed"] is None else "fail"
                  for r in checks]
        print(key, *status, flush=True)
    for path, content in generate():
        if (HERE.parents[1] / path).read_bytes() != content.encode():
            raise ValueError(f"Reconstruction differs from {path}")
        print("Matched", path, flush=True)
    subprocess.run([sys.executable, str(HERE / "cone.py")], check=True)
