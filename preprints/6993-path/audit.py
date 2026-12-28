"""Small shared reader for checked files and comparisons in Markdown tables."""

import csv
import gzip
import math
import operator
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def equal(computed, recorded):
    require(
        math.isclose(float(computed), float(recorded), rel_tol=1e-9, abs_tol=1e-9),
        f"Computed {computed}, recorded {recorded}",
    )


def one(rows):
    (single,) = rows
    return single


def table(study, filename):
    path = f"data/{filename}"
    read = gzip.open if path.endswith(".gz") else open
    with read(HERE / path, "rt", encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


# A Markdown row contains two operands and a comparison. No execution of prose.
COMPARE = {
    ">": operator.gt,
    ">=": operator.ge,
    "<": operator.lt,
    "<=": operator.le,
    "==": operator.eq,
}


def rules(study):
    text = (HERE / "README.md").read_text(encoding="utf-8")
    heading = "| Test | Requirement | Comparison |"
    require(text.count(heading) == 1, f"Expected one decision table for {study}")
    rows = text.split(heading)[1].strip().split("\n\n")[0].splitlines()
    result = {}
    for raw in rows[1:]:
        test, label, comparison = (v.strip() for v in raw.strip("|").split("|"))
        expr = re.fullmatch(
            r"`([a-z_]+) (>=|<=|==|>|<) ([a-z_]+|-?\d+(?:\.\d+)?)`", comparison
        )
        require(expr, f"Invalid comparison: {comparison}")
        result.setdefault(test, []).append((label, *expr.groups()))
    return result


def compare(rows, measurements):
    tests = []
    for label, left, symbol, right in rows:
        lhs = measurements[left]
        rhs = measurements[right] if right[0].isalpha() else float(right)
        require(
            all(v is None or math.isfinite(v) for v in (lhs, rhs)),
            "Non-finite measurement",
        )
        passed = None if lhs is None or rhs is None else COMPARE[symbol](lhs, rhs)
        tests.append(
            dict(
                label=label,
                rule=f"{left} {symbol} {right}",
                left=lhs,
                sign=symbol,
                right=rhs,
                passed=passed,
            )
        )
    return tests
